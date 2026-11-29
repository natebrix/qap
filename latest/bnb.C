#include <cstdlib>
#include "util.h"
#include "linalg.h"
#include "bnb.h"
#include "stats.h"
#include "solution.h"
#include "qpbnd.h"
#include "branch.h"

#ifdef HAVE_EVB3
#include "evb3.h"
#endif

#include <fstream>
#include <algorithm>
#include <iomanip>
#include <vector>
#include "state.h"
#include <csignal>

// Saving state (driver flags -o, -k, -t, -r; see state.h).
const char *bnb_state_file = NULL;   // where to write state (-o)
double bnb_checkpoint_every = 0;     // CPU seconds between checkpoints (-k); 0 = never
double bnb_time_limit = 0;           // stop after this many CPU seconds (-t); 0 = never
bool bnb_resumed = false;            // stats were loaded from a state file (-r)
bool bnb_stopped = false;            // set when bnb() stops on the time limit
// Set by SIGUSR1 (see driver.C): save state and stop at the next node, like -t.
// bench/parallel.py uses it to take work back from a busy worker.
volatile sig_atomic_t bnb_stop_requested = 0;
// -U FILE (docs/distributed/plan.md 5.2): an incumbent published elsewhere,
// "obj [p0 .. p(n-1)]" in the state file's convention, re-read at node
// boundaries every bnb_incumbent_every nodes or at once after SIGUSR2, and
// adopted when lower. Any attained objective is a safe cutoff at any time.
const char *bnb_incumbent_file = NULL;
int bnb_incumbent_every = 50;
volatile sig_atomic_t bnb_incumbent_poke = 0;

static void read_incumbent_file(QAPSolution *s, int n)
{
  FILE *f = fopen(bnb_incumbent_file, "r");
  if (!f) return;
  double obj;
  if (fscanf(f, "%lf", &obj) == 1 && obj < s->getObjective()) {
    // "obj" alone is a value without its solution; "obj p0 .. p(n-1)" must be a
    // permutation (a partial or invalid one is a damaged file: the value is
    // not adopted either, since nothing says which objective it belongs to)
    std::vector<int> p(n), seen(n, 0);
    int given = 0;
    bool valid = true;
    for (int i = 0; i < n && valid; i++) {
      if (fscanf(f, "%d", &p[i]) != 1) break;
      given++;
      valid = p[i] >= 0 && p[i] < n && !seen[p[i]]++;
    }
    if (given == 0) {
      s->setObjective(obj);
      s->ifs_found = 0;   // the printed permutation would belong to an older objective
      std::cout << "incumbent from file: " << std::setprecision(17) << obj
                << std::setprecision(6) << " (no permutation)" << std::endl;
    } else if (valid && given == n) {
      s->setObjective(obj);
      s->setPermutation(p.data());
      s->ifs_found = 1;
      std::cout << "incumbent from file: " << std::setprecision(17) << obj << std::setprecision(6) << std::endl;
    } else {
      std::cerr << "incumbent file " << bnb_incumbent_file << ": " << obj
                << " with a partial or invalid permutation; ignored" << std::endl;
    }
  }
  fclose(f);
}

// DNN bound (-x dmin:dmax[:maxgap[:hopeless[:warm]]]): applied to nodes QPB does not
// fathom at depths dmin..dmax whose relative gap (inc - QPB)/(inc - root QPB)
// is at most maxgap. Off while dnn_max_depth < 0.
int dnn_min_depth = 0, dnn_max_depth = -1;
double dnn_max_gap = 1.0;
int dnn_hopeless_after = 0;          // DNNParams::hopeless_after; 0 = never give up
int dnn_hopeless_after_warm = 0;     // DNNParams::hopeless_after_warm (dnn.giveup_warm); 0 = as dnn_hopeless_after
int dnn_warm = 0;                    // start a child's DNN from its parent's (1) or not (0)
#ifdef HAVE_DNN
#include "dnn.h"
#include "dnncut.h"
#include <unistd.h>
static void free_dnn_warm(void *p) { delete (DNNWarm *)p; }
#endif
#include <math.h>
#include <cmath>
#include <string>
#include <map>
#include "settings.h"
//#include <time.h>

/*
 QAP_NODE_TRACE=file (settings.C, diagnostic): one line per node taken off
 the stack, appended where its fate is decided, so a node restored from a
 state file is traced by the process that decides it (not the nodes -d sets
 aside, not the estimator's dives):

   node <depth> <fixes> <qpb> <dnn> <cut> <cutoff> <outcome> <rule> <line> <kids> <cpu>

 fixes    facility:location pairs in the order they were made (history), "-"
          at the root: a node's parent has its fixes less the last pair
 qpb      the bound computed at the node (QPB, or GLB); dnn the DNN first
          solve's bound; cut the cut phase's best; "-" where not computed
 cutoff   incumbent - DELTA, against which the node was decided ("-": no
          incumbent yet)
 outcome  Q, D, C fathomed by QPB, the DNN first solve, the cut phase (as the
          fathoms-by-cause table counts them: Q is every other fathom); P
          discarded when popped (pop_f_level); E enumerated (three or fewer
          free facilities); B branched
 rule     the params level that chose the line (pick_param); line r<facility>
          or c<location>; kids the children created; all three "-" unless B
 cpu      CPU seconds from the pop to the line
 The node counter counts every line but P's: lines = node + sum(pop_f_level).
*/
static void node_trace(const char *file, const QAPAssignment &a, char outcome,
		       double qpb, double dnn, double cut, double cutoff, double t0,
		       int rule = 0, bool row = true, int line = 0, int kids = 0)
{
  std::string fixes;
  char b[64];
  for (int k = 0; k < a.nfix; k++) {
    snprintf(b, sizeof b, "%s%d:%d", k ? "," : "", (int)a.history[k], (int)a.p[a.history[k]]);
    fixes += b;
  }
  char vq[32] = "-", vd[32] = "-", vc[32] = "-", vu[32] = "-", vr[16] = "-", vl[16] = "-", vk[16] = "-";
  if (!std::isnan(qpb)) snprintf(vq, sizeof vq, "%.4f", qpb);
  if (!std::isnan(dnn)) snprintf(vd, sizeof vd, "%.4f", dnn);
  if (!std::isnan(cut)) snprintf(vc, sizeof vc, "%.4f", cut);
  if (cutoff < 1e99) snprintf(vu, sizeof vu, "%.4f", cutoff);   // (1e100 or inf before an incumbent)
  if (outcome == 'B') {
    snprintf(vr, sizeof vr, "%d", rule);
    snprintf(vl, sizeof vl, "%c%d", row ? 'r' : 'c', line);
    snprintf(vk, sizeof vk, "%d", kids);
  }
  double cpu = (clock() - t0) / CLOCKS_PER_SEC;
  if (cpu < 0) cpu += CLOCK_ROLLOVER;   // as stopIteration
  // one fprintf per line, appended: processes may share the file
  if (FILE *f = fopen(file, "a")) {
    fprintf(f, "node %d %s %s %s %s %s %c %s %s %s %.6f\n", a.depth, fixes.empty() ? "-" : fixes.c_str(),
	    vq, vd, vc, vu, outcome, vr, vl, vk, cpu);
    fclose(f);
  }
}

// DNN strong branching (sb.*; experiments/branching_lab/root). Off while sb_max_depth < 0.
// sb_gap, sb_power, sb_exp: (depth, value) pairs by increasing depth, from sb.gap, sb.power and sb.exp: a
// node takes the pair with the largest depth that is at most its own.
int sb_min_depth = 0, sb_max_depth = -1;
static std::vector<std::pair<int, double>> sb_gap, sb_power, sb_exp;

// "D:V[,D:V...]" with increasing depths D and V >= lo into pairs; false when it does not parse
static bool sb_depth_list(const char *text, double lo, std::vector<std::pair<int, double>> &out)
{
  for (const char *f = text; *f; ) {
    int d, used = 0;
    double v;
    if (sscanf(f, "%d:%lf%n", &d, &v, &used) != 2 || d < 0 || !(v >= lo) || (f[used] && f[used] != ',') ||
	(!out.empty() && d <= out.back().first))
      return false;
    out.push_back({d, v});
    f += used;
    if (*f == ',') { f++;  if (!*f) return false; }
  }
  return true;
}
// the value of the last pair whose depth is at most this one; false when there is none
static bool sb_at_depth(const std::vector<std::pair<int, double>> &list, int depth, double &v)
{
  for (size_t k = list.size(); k-- > 0; )
    if (depth >= list[k].first) { v = list[k].second;  return true; }
  return false;
}

// The sb.* settings into the globals, once the registry is complete (driver.C). A value that does
// not parse, or depths at which a node cannot have its own DNN state, stops the run with exit code 2.
void sb_apply_settings()
{
  const char *depths = setting_s("sb.depths");
  const char *gap = setting_s("sb.gap");
  if (!*depths) {
    if (*gap) { std::cerr << "sb.gap is set without sb.depths" << std::endl;  exit(2); }
    return;
  }
#ifdef HAVE_DNN
  int dmin, dmax;
  char tail;
  if (sscanf(depths, "%d:%d%c", &dmin, &dmax, &tail) != 2 || dmin < 0 || dmin > dmax) {
    std::cerr << "sb.depths needs dmin:dmax with 0 <= dmin <= dmax, not '" << depths << "'" << std::endl;
    exit(2);
  }
  if (dnn_max_depth < 0 || !dnn_warm || dmin < dnn_min_depth || dmax > dnn_max_depth) {
    std::cerr << "sb.depths " << depths << ": a node needs its own DNN state there (dnn.depths "
	      << setting_s("dnn.depths") << " must cover it, with dnn.warm = 1)" << std::endl;
    exit(2);
  }
  if (!sb_depth_list(gap, 0.0, sb_gap)) {
    std::cerr << "sb.gap needs D:G[,D:G...] with increasing depths D and G >= 0, not '" << gap << "'" << std::endl;
    exit(2);
  }
  const char *power = setting_s("sb.power");
  const std::string plist = strchr(power, ':') ? std::string(power) : std::string("0:") + power;   // a bare P: every depth
  if (!sb_depth_list(plist.c_str(), 0.01, sb_power) || sb_power.empty() || sb_power[0].first > dmin) {
    std::cerr << "sb.power needs P or D:P[,D:P...] with increasing depths D from at most " << dmin
	      << " (sb.depths) and P >= 0.01, not '" << power << "'" << std::endl;
    exit(2);
  }
  const char *expo = setting_s("sb.exp");
  const std::string elist = !*expo || strchr(expo, ':') ? std::string(expo) : std::string("0:") + expo;   // a bare L: every depth
  if (!sb_depth_list(elist.c_str(), 0.0, sb_exp)) {
    std::cerr << "sb.exp needs L or D:L[,D:L...] with increasing depths D and L >= 0, not '" << expo << "'" << std::endl;
    exit(2);
  }
  sb_min_depth = dmin;
  sb_max_depth = dmax;
  std::cout << "DNN strong branching at depths " << dmin << "-" << dmax << ": " << setting_s("sb.k")
	    << " rows and columns by marginal score";
  if (setting_i("sb.all") >= 0) std::cout << " (every line through depth " << setting_s("sb.all") << ")";
  std::cout << ", " << setting_s("sb.iters") << " iterations a child, score sum of shortfall^P with P " << power
	    << " (from depth D: P)";
  if (*expo) std::cout << ", or of exp(L shortfall / the node's gap) - 1 with L " << expo << " (from depth D: L; 0: the power)";
  if (*gap) std::cout << ", relative gap at least " << gap << " (from depth D: G)";
  std::cout << std::endl;
#else
  std::cerr << "sb.depths: this build has no DNN bound (make with HAVE_DNN)" << std::endl;
  exit(2);
#endif
}

#ifdef HAVE_DNN
// A strong-branching node's child solves, kept for the process: a node met again (the estimator's
// dives pass the same top nodes many times) costs nothing the second time. QAP_SB_PROGRESS=file
// (settings.C, run) also appends every child solve to the file and loads it at the first node, so a
// node whose process stopped mid-way (a kill, a restart) repeats only what is missing:
//   sb-child <settings hash> <root bound> <fixes> <row>:<col> iters <limit> cutoff <cutoff> lb <bound> fathomed <0|1> it <iterations> cpu <s>
// A child is reused only under the same settings (the hash covers the params file), root bound (the
// instance), node (its fixes, sorted), cell (original indices), iteration limit and cutoff.
struct SBChild { double lb; bool fathomed; };
// sb.reuse = 2: a child's state after its strong-branching solve, by cell (original row, column)
typedef std::map<std::pair<int, int>, DNNWarm> SBStates;
static void free_sb_states(void *p) { delete (SBStates *)p; }
static std::map<std::string, SBChild> sb_done;
static std::string sb_child_key(const std::string &run, const std::string &fixes, int row, int col, int limit, double cutoff)
{
  char b[96];
  snprintf(b, sizeof b, " %d:%d iters %d cutoff %.4f", row, col, limit, cutoff);
  return run + " " + fixes + b;
}
static void sb_progress_load(const char *file)
{
  FILE *f = fopen(file, "r");
  if (!f) return;
  char line[4096], hash[64], root[64], fixes[2048];
  while (fgets(line, sizeof line, f)) {
    int row, col, limit, fath, it;
    double cutoff, lb, cpu;
    if (sscanf(line, "sb-child %63s %63s %2047s %d:%d iters %d cutoff %lf lb %lf fathomed %d it %d cpu %lf",
	       hash, root, fixes, &row, &col, &limit, &cutoff, &lb, &fath, &it, &cpu) == 11)
      sb_done[sb_child_key(std::string(hash) + " " + root, fixes, row, col, limit, cutoff)] = {lb, fath != 0};
  }
  fclose(f);
}

// At a branching node of depth sb.depths that kept its DNN state (its bound ran and missed), the
// candidate lines are the sb.k rows and the sb.k columns with the largest marginal scores (the sum of
// squared x_ij over the line: rule 9's score), or every free line through depth sb.all; columns only
// where no symmetry is left, and a row's children are the columns select() would create
// (branch_children). Every child of a candidate that QPB's U does not already drop is bounded with
// sb.iters ADMM iterations, warm from the node's state as its own first solve would be, and under the
// node's cut pool where it hands one on (pool.on; in the pool form also where pool.cp = 1 gives the
// child's own first solve the CP form); no give-up, no cut phase. A child's bound is never taken below
// QPB's for it (a pooled solve can end without a certificate). A line's score is the sum
// over its children of shortfall^P (shortfall: cutoff - the child's bound, 0 when it fathoms or QPB
// drops it), P from sb.power = D:P,... by depth, or with sb.exp = D:L,... of exp(L shortfall / gap) - 1,
// gap the cutoff less the node's bound (experiments/line_truth: a subtree's work is exponential in its
// root's shortfall, and at wil50's and sko42's depth-2 nodes this form took the cheap line where the
// plain sum did not). The default is the power, 8 at the root and 1 below. At a root
// the children are all far from fathoming and a row is as bad as its worst ones: the plain sum picked
// the worst tree run at nug30 and at tho30, the 8th power the best row run at nug30 and production's
// at tho30. Below the root many children fathom or nearly, their number counts, and the sum did
// better (nug30 under r23: 3,020 nodes against 3,374 with the 8th power at depths 1 and 2). The node
// branches on the line with the least score, ties to the larger marginal score. sb.gap = D:G,...:
// from depth D on only at nodes whose relative gap (inc - the node's last DNN bound) / (inc - root
// QPB bound) is at least G.
// Returns whether it set bp to a line (BRANCH_FIXED). Its CPU is in the node's time (t_level) and in
// stats' sb_*_level; QAP_SB_TRACE=file gets a line per node with every candidate's score.
static bool dnn_strong_branch(QAP *q, const QAPAssignment &node, int n, int m, const MAT *U, double qpb,
			      double inc, double node_lb, const DNNWarm &pw, const std::vector<double> &xbar,
			      const std::string &pool_out, BranchParameters *bp, QAPStatistics *stats,
			      std::map<std::pair<int, int>, SBChild> *line_out, SBStates *states_out)
{
  if (node.depth < sb_min_depth || node.depth > sb_max_depth || pw.m != m || m < 3 || inc >= 1e99 ||
      (int)xbar.size() != m * m)
    return false;
  const double rel_gap = (inc - node_lb) / std::max(inc - stats->root_bound, 1e-9);
  double min_gap = 0.0, power = 1.0;
  if (sb_at_depth(sb_gap, node.depth, min_gap) && rel_gap < min_gap) return false;
  sb_at_depth(sb_power, node.depth, power);
  double exp_l = 0.0;   // sb.exp at this depth (0: the power)
  sb_at_depth(sb_exp, node.depth, exp_l);
  static const int sb_k = (int)setting_i("sb.k"), sb_all = (int)setting_i("sb.all"), sb_iters = (int)setting_i("sb.iters");
  static const int warm_y = (int)setting_i("dnn.warm_y");
  static const int pool_on = (int)setting_i("pool.on"), cut_side = (int)setting_i("cut.side");
  static const char *progress_file = *setting_s("QAP_SB_PROGRESS") ? setting_s("QAP_SB_PROGRESS") : NULL;
  static const char *trace_file = *setting_s("QAP_SB_TRACE") ? setting_s("QAP_SB_TRACE") : NULL;
  static bool progress_loaded = false;
  if (progress_file && !progress_loaded) { progress_loaded = true;  sb_progress_load(progress_file); }
  // this run in the progress keys: the settings' hash and the root bound
  static std::string run_key;
  if (run_key.empty()) {
    const std::string rec = settings_record();
    char b[64];
    snprintf(b, sizeof b, " %.6f", stats->root_bound);
    run_key = rec.substr(0, rec.find(' ')) + b;
  }

  const clock_t t0 = clock();
  std::vector<int> frow, fcol;   // original index of each local row / column
  for (int r = 0; r < n; r++) if (node.p[r] <= NONE) frow.push_back(r);
  for (int c = 0; c < n; c++) if (node.pinv[c] <= NONE) fcol.push_back(c);
  if ((int)frow.size() != m || (int)fcol.size() != m) return false;
  std::vector<char> col_child;
  const bool cols_ok = branch_children(node, col_child);

  // the candidates
  std::vector<double> rs(m, 0.0), cs(m, 0.0);
  for (int a = 0; a < m; a++)
    for (int b = 0; b < m; b++) {
      const double v = xbar[a * m + b] * xbar[a * m + b];
      rs[a] += v;  cs[b] += v;
    }
  struct Cand { bool row; int k; double marg; double score; int open; bool cut; };   // cut: left early (sb.early)
  std::vector<Cand> cand;
  const int take = node.depth <= sb_all ? m : std::min(sb_k, m);
  std::vector<int> by(m);
  for (int a = 0; a < m; a++) by[a] = a;
  std::sort(by.begin(), by.end(), [&](int a, int b) { return rs[a] != rs[b] ? rs[a] > rs[b] : a < b; });
  for (int t = 0; t < take; t++) cand.push_back({true, by[t], rs[by[t]], 0.0, 0, false});
  if (cols_ok) {
    for (int a = 0; a < m; a++) by[a] = a;
    std::sort(by.begin(), by.end(), [&](int a, int b) { return cs[a] != cs[b] ? cs[a] > cs[b] : a < b; });
    for (int t = 0; t < take; t++) cand.push_back({false, by[t], cs[by[t]], 0.0, 0, false});
  }

  // QAP_SB_LINES=r31,c0,...: more candidate lines, by original index (an experiment: what would strong
  // branching make of the line another rule took?). Columns only where columns are candidates at all.
  static const char *sb_lines = *setting_s("QAP_SB_LINES") ? setting_s("QAP_SB_LINES") : NULL;
  if (sb_lines) {
    for (const char *t = sb_lines; *t; ) {
      const bool row = *t == 'r';
      if (*t != 'r' && *t != 'c') break;
      char *end = NULL;
      const long idx = strtol(t + 1, &end, 10);
      if (end == t + 1) break;
      int k = -1;
      for (int a = 0; a < m; a++) if ((row ? frow[a] : fcol[a]) == idx) k = a;
      bool have = false;
      for (const Cand &c : cand) if (c.row == row && c.k == k) have = true;
      if (k >= 0 && !have && (row || cols_ok)) cand.push_back({row, k, row ? rs[k] : cs[k], 0.0, 0, false});
      t = *end == ',' ? end + 1 : end;
    }
  }

  std::string fixes;   // the node's key in the progress file and the trace: its fixes, sorted
  {
    char b[32];
    for (int r = 0; r < n; r++)
      if (node.p[r] > NONE) { snprintf(b, sizeof b, "%s%d:%d", fixes.empty() ? "" : ",", r, (int)node.p[r]);  fixes += b; }
    if (fixes.empty()) fixes = "-";
  }

  // the children's bounds: a cell's shortfall is shared by its row and its column
  const double cutoff = inc - DELTA;
  DNNPool pool;
  const bool pooled = pool_on && !pool_out.empty() && dnn_pool_decode(pool_out, pool) &&
    pool.side == cut_side && !pool.cuts.empty();
  std::vector<double> memo((size_t)m * m, NAN);
  std::vector<SBChild> cell_res((size_t)m * m, SBChild{-HUGE_VAL, false});   // a cell's DNN result, solved here or reused
  std::vector<char> cell_have((size_t)m * m, 0);
  long solves = 0, iters = 0, reused = 0, retried = 0, failed = 0;
  static const int dnn_retry = (int)setting_i("dnn.retry");
  // sb.reuse = 2 (with sb.early): the states of the best complete line's children and of the line being
  // bounded, by local cell; the others are dropped as each line ends (two lines' worth at most)
  static const int sb_reuse_states = (int)setting_i("sb.reuse") >= 2 && (int)setting_i("sb.early") > 0;
  const bool keep_states = sb_reuse_states && states_out != NULL;
  std::map<std::pair<int, int>, DNNWarm> cell_state;
  // the shortfall of the child at cell (a, b), local indices, found once: QPB's drop, the cache, or its DNN solve
  auto eval = [&](const int a, const int b) -> double {
      double &sh = memo[(size_t)a * m + b];
      if (!std::isnan(sh)) return sh;
      const double qpb_child = U->me[a][b] + qpb;   // QPB's bound for the child
      if (qpb_child >= inc - DELTA_BRANCH) { sh = 0.0;  return sh; }   // QPB drops this child
      // the child's bound before its solve: QPB's for it, or the node's (node.bound, what branch() hands a
      // child, and the node's last DNN bound), which holds for every child
      const double inherited = std::max(qpb_child, std::max(node_lb, (double)node.bound));
      // a solve that failed: unfathomed and below QPB's bound for the child, or no certificate (-inf, NaN).
      // Not dnn.retry's test at a node (1% of |incumbent| below the inherited bound): a child solve stops at
      // sb.iters, and one that is only short of converged ends between QPB's bound and the inherited one
      // (tai15b's root: 52 to 196 of 222 children are 1% below at 150 to 1 iterations, none below QPB's),
      // while the failures dnn.retry is for end far below QPB's (sko42 -36,269, tai35b -3.1e11, -inf)
      auto fails = [&](double lb, bool fath) { return !fath && !(lb >= qpb_child); };
      // the child's shortfall from its DNN bound, never below the inherited one (and so finite whatever the solve returned)
      auto shortfall = [&](double lb, bool fath) {
	if (fails(lb, fath)) failed++;
	double best = inherited;
	if (lb > best) best = lb;
	return fath ? 0.0 : std::max(0.0, cutoff - best);
      };
      const std::string key = sb_child_key(run_key, fixes, frow[a], fcol[b], sb_iters, cutoff);
      {
	auto it = sb_done.find(key);
	if (it != sb_done.end()) {
	  sh = shortfall(it->second.lb, it->second.fathomed);
	  cell_res[(size_t)a * m + b] = it->second;  cell_have[(size_t)a * m + b] = 1;
	  reused++;
	  return sh;
	}
      }
      const clock_t tc = clock();
      QAPAssignment kid = node;
      kid.fix(frow[a], fcol[b]);
      QAP qc;
      reduceQAP(q, &qc, kid);
      DNNParams lp;
      lp.gamma1 = setting_d("dnn.gamma1");  lp.gamma = setting_d("dnn.gamma");
      lp.cheb_degree = (int)setting_i("dnn.cheb");  lp.tight_lam = (int)setting_i("dnn.tight_lam");
      lp.momentum = setting_d("dnn.momentum");
      lp.beta = setting_d("dnn.beta");  lp.refresh = (int)setting_i("dnn.refresh");
      lp.hopeless_after = 0;  lp.hopeless_after_warm = 0;  lp.max_iter = sb_iters;
      DNNWarm cw;
      const DNNWarm *sp = NULL;
      if (warm_y > 0 && dnn_warm_child(pw, a, b, cw, warm_y) && !cw.Y.empty()) { sp = &cw;  lp.warm_primal = 1; }
      else if (dnn_warm_child(pw, a, b, cw)) sp = &cw;
      DNNResult rr;
      DNNWarm kept_state;   // sb.reuse = 2: the child's state at the end of this solve
      if (pooled) {
	std::vector<int> fo, oo, fa(n, -1);
	for (int z = 0; z < n; z++) {
	  if ((cut_side == 0 ? kid.p[z] : kid.pinv[z]) == NONE) fo.push_back(z);
	  if ((cut_side == 0 ? kid.pinv[z] : kid.p[z]) == NONE) oo.push_back(z);
	  else fa[z] = cut_side == 0 ? kid.pinv[z] : kid.p[z];
	}
	DNNPool mid;
	DNNCutParams pc;
	pc.side = cut_side;  pc.pool_in = &pool;  pc.pool_out = &mid;
	pc.other_orig = &oo;  pc.fixed_at = &fa;  pc.pool_check = 0;
	rr = dnn_pool_bound(qc.A, qc.B, qc.C, qc.shift, cutoff, lp, fo, n, pc, sp, keep_states ? &kept_state : NULL);
      } else
	rr = dnn_bound(qc.A, qc.B, qc.C, qc.shift, cutoff, lp, sp, keep_states ? &kept_state : NULL);
      // dnn.retry = 1, the two retries of a node's own first solve: a pooled solve that failed again without the
      // pool, and a solve from the node's state that failed again cold (each with sb.iters); the best certified
      // bound counts
      int retry = 0;
      auto again = [&](const DNNWarm *from) {
	DNNResult r2 = dnn_bound(qc.A, qc.B, qc.C, qc.shift, cutoff, lp, from, NULL);
	r2.iterations += rr.iterations;
	if (r2.status != DNN_FATHOMED && !(r2.lb > rr.lb)) { r2.lb = rr.lb;  r2.status = rr.status; }
	rr = r2;
	solves++;
      };
      if (dnn_retry && pooled && fails(rr.lb, rr.status == DNN_FATHOMED)) { retry |= 1;  again(sp); }
      if (dnn_retry && sp && fails(rr.lb, rr.status == DNN_FATHOMED)) { retry |= 2;  lp.warm_primal = 0;  again(NULL); }
      if (retry) retried++;
      const bool fath = rr.status == DNN_FATHOMED;
      sh = shortfall(rr.lb, fath);
      solves++;  iters += rr.iterations;
      sb_done[key] = {rr.lb, fath};
      cell_res[(size_t)a * m + b] = {rr.lb, fath};  cell_have[(size_t)a * m + b] = 1;
      // the state of a solve that ran once from the node's state and neither fathomed nor failed
      if (keep_states && !retry && !fath && !fails(rr.lb, fath) && kept_state.m == m - 1 && !kept_state.Z.empty())
	std::swap(cell_state[std::make_pair(a, b)], kept_state);
      if (progress_file)
	if (FILE *f = fopen(progress_file, "a")) {   // one fprintf per line: processes share the file
	  fprintf(f, "sb-child %s %s %d:%d iters %d cutoff %.4f lb %.4f fathomed %d it %d cpu %.2f retry %d\n", run_key.c_str(),
		  fixes.c_str(), frow[a], fcol[b], sb_iters, cutoff, rr.lb, fath ? 1 : 0, rr.iterations,
		  (double)(clock() - tc) / CLOCKS_PER_SEC, retry);
	  fclose(f);
	}
      return sh;
  };
  // a candidate line's cells: for a row, the columns select() would make children (symmetry)
  std::vector<std::pair<int, int> > cl;
  auto cells = [&](const Cand &c) {
    cl.clear();
    for (int t = 0; t < m; t++) {
      const int a = c.row ? c.k : t, b = c.row ? t : c.k;
      if (c.row && !col_child[fcol[b]]) continue;
      cl.push_back(std::make_pair(a, b));
    }
  };
  static const int sb_early = (int)setting_i("sb.early"), sb_reuse = (int)setting_i("sb.reuse");
  double smax = 0.0;
  // the largest shortfall a child of this node can have (the cutoff less the node's bound), known before any
  // solve: the unit of sb.early's scores and of sb.exp's
  const double dmax = std::max(cutoff - std::max(node_lb, (double)node.bound), 1e-9);
  // a child's term in its line's score: a power of its shortfall over unit, or with sb.exp the exponential
  // form, whose choice depends on the unit (a power's does not) and so takes the node's gap in both paths
  auto term = [&](double sh, double unit) { return exp_l > 0.0 ? expm1(exp_l * sh / dmax) : pow(sh / unit, power); };
  if (sb_early <= 0) {
  for (const Cand &c : cand) {
    cells(c);
    for (size_t t = 0; t < cl.size(); t++) eval(cl[t].first, cl[t].second);
  }

  // the scores: shortfalls over the largest at the node, so that the power stays in range
  for (double v : memo) if (!std::isnan(v)) smax = std::max(smax, v);
  for (Cand &c : cand)
    for (int t = 0; t < m; t++) {
      const double sh = memo[c.row ? (size_t)c.k * m + t : (size_t)t * m + c.k];
      if (std::isnan(sh) || sh <= 0.0) continue;
      c.score += term(sh, smax);
      c.open++;
    }
  } else {
    // sb.early: a line's score is a sum of nonnegative terms, so a line is out as soon as its partial sum
    // passes the best complete line's, and its other children are not solved. The line chosen is the one
    // every child's solve would choose (to the rounding of the sums). Scores are over smax's bound, the
    // largest shortfall a child of this node can have (the cutoff less the node's bound), known before
    // any solve. Lines in decreasing marginal score, the likeliest winner first; a line's cells: those
    // already known (they cost nothing), then by decreasing x_ij of the node's marginals (sb.early = 1:
    // the children nearest the node's bound, the largest shortfalls) or by increasing QPB bound (2).
    std::vector<int> order(cand.size());
    for (size_t t = 0; t < order.size(); t++) order[t] = (int)t;
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return cand[x].marg > cand[y].marg; });
    double best_score = HUGE_VAL;
    int best_at = order.empty() ? 0 : order[0];   // the best complete line so far (the first one is complete)
    for (size_t o = 0; o < order.size(); o++) {
      Cand &c = cand[order[o]];
      cells(c);
      auto known = [&](const std::pair<int, int> &ab) { return !std::isnan(memo[(size_t)ab.first * m + ab.second]); };
      auto key = [&](const std::pair<int, int> &ab) {
	return sb_early == 2 ? -(double)U->me[ab.first][ab.second] : xbar[(size_t)ab.first * m + ab.second];
      };
      std::stable_sort(cl.begin(), cl.end(), [&](const std::pair<int, int> &x, const std::pair<int, int> &y) {
	const bool kx = known(x), ky = known(y);
	return kx != ky ? kx : key(x) > key(y);
      });
      for (size_t t = 0; t < cl.size(); t++) {
	const double sh = eval(cl[t].first, cl[t].second);
	if (sh > 0.0) { c.score += term(sh, dmax);  c.open++; }
	if (c.score > best_score) { c.cut = true;  break; }
      }
      if (!c.cut && c.score < best_score) { best_score = c.score;  best_at = (int)order[o]; }
      if (keep_states) {   // keep the states on the best complete line only
	for (std::map<std::pair<int, int>, DNNWarm>::iterator it = cell_state.begin(); it != cell_state.end(); ) {
	  const Cand &bc = cand[best_at];
	  const bool on_best = bc.row ? it->first.first == bc.k : it->first.second == bc.k;
	  if (on_best) ++it; else cell_state.erase(it++);
	}
      }
    }
    for (double v : memo) if (!std::isnan(v)) smax = std::max(smax, v);
  }
  const Cand *best = NULL;
  for (const Cand &c : cand)
    if (!c.cut && (!best || c.score < best->score || (c.score == best->score && c.marg > best->marg))) best = &c;
  // sb.reuse: the chosen line's children as bounded here, for the caller (a child fathomed here is not
  // created; the others start from their bound here)
  long line_fath = 0, line_have = 0, line_states = 0;
  if (keep_states) {
    for (std::map<std::pair<int, int>, DNNWarm>::iterator it = cell_state.begin(); it != cell_state.end(); ++it) {
      const bool on = best->row ? it->first.first == best->k : it->first.second == best->k;
      if (!on) continue;
      std::swap((*states_out)[std::make_pair(frow[it->first.first], fcol[it->first.second])], it->second);
      line_states++;
    }
  }
  if (line_out && sb_reuse > 0) {
    cells(*best);
    for (size_t t = 0; t < cl.size(); t++) {
      const size_t at = (size_t)cl[t].first * m + cl[t].second;
      if (!cell_have[at]) continue;
      (*line_out)[std::make_pair(frow[cl[t].first], fcol[cl[t].second])] = cell_res[at];
      line_have++;  line_fath += cell_res[at].fathomed ? 1 : 0;
    }
  }
  bp->how = BRANCH_FIXED;
  bp->choose_row = best->row;
  bp->fixed_index_in_U = best->k;
  bp->fixed_index_in_assign = best->row ? frow[best->k] : fcol[best->k];

  const double cpu = (double)(clock() - t0) / CLOCKS_PER_SEC;
  stats->anotherStrongBranch(node.depth, solves, iters, cpu);
  if (trace_file) {
    char buf[256];
    snprintf(buf, sizeof buf, "sb depth %d fixes ", node.depth);
    std::string msg = buf + fixes;   // (the fixes of a deep node are longer than buf)
    snprintf(buf, sizeof buf, " gap %.4f | chose %c%d score %.6g open %d | %ld solves%s, %ld reused, %ld retried, %ld failed, %ld iterations, %.2f CPU s, largest shortfall %.4f |",
	     rel_gap, best->row ? 'r' : 'c', bp->fixed_index_in_assign, best->score,
	     best->open, solves, pooled ? " (pooled)" : "", reused, retried, failed, iters, cpu, smax);
    msg += buf;
    for (const Cand &c : cand) {   // line:marginal score:score:children still open
      snprintf(buf, sizeof buf, " %c%d:%.4f:%s%.6g:%d", c.row ? 'r' : 'c', c.row ? frow[c.k] : fcol[c.k], c.marg,
	       c.cut ? ">" : "", c.score, c.open);
      msg += buf;
    }
    if (line_out && sb_reuse > 0) {
      snprintf(buf, sizeof buf, " | reuse %ld children, %ld fathomed, %ld states", line_have, line_fath, line_states);
      msg += buf;
    }
    if (FILE *f = fopen(trace_file, "a")) { fprintf(f, "%s\n", msg.c_str());  fclose(f); }
  }
  return true;
}
#endif

void list_clean_up(Node *&todo, double val, QAPStatistics *s);

//extern stopwatch s_init,s_fw,s_update,s_lap,s_dir;

#ifdef HAVE_EVB3
void use_EVB3(QAP *&q)
{
  QAP *q_evb3;
  EVB3 evb3;

  q_evb3 = new QAP(*q);
  evb3.set_fm(-750);
  evb3.set_maxit(100);
  evb3.perturb(q,q_evb3);
  delete q;
  q = q_evb3;
}
#endif

/*
============================================================

 solveSmallQAP(q,a,obj,p);

 Like solveSize3QAP, for nodes with fewer than three unassigned
 facilities. The search never creates such nodes itself (size-3
 nodes are enumerated), but the root of an n <= 2 problem is
 one, and the bound code cannot handle it.

============================================================
 */
void solveSmallQAP(QAP *q,const QAPAssignment &a,double &obj_save,
		   int *p_save)
{
  int rows[3], cols[3], m = 0, k = 0;
  Index *p = copy_array<Index>(a.p,a.n);

  for(int i=0;i<a.n;i++) if(a.p[i] < 0)    rows[m++] = i;
  for(int j=0;j<a.n;j++) if(a.pinv[j] < 0) cols[k++] = j;

  obj_save = 1e100;
  std::sort(cols, cols + m);
  do {
    for(int i=0;i<m;i++) p[rows[i]] = cols[i];
    double obj = QAPobjective(q,p,a.n);
    if(obj < obj_save) {
      obj_save = obj;
      for(int i=0;i<a.n;i++) p_save[i] = p[i];
    }
  } while(std::next_permutation(cols, cols + m));
  delete [] p;
}

/*
============================================================

 solveSize3QAP(q,a,obj,p);

 Assume that a corresponds to a QAPAssignment where all 
 facilities have been assigned to locations, except three.
 Then there are six different assignments that could be
 made to the remaining variables.

 solveSize2QAP makes the six remaining assignments, compares
 objective values, and returns the permutation corresponding
 to the smallest objective value in p.

============================================================
 */
void solveSize3QAP(QAP *q,const QAPAssignment &a,double &obj_save,
			  int *p_save)
{
  Index *p;
  double obj[6];
  int i;
  int r1,r2,r3,c1,c2,c3;

  p = copy_array<Index>(a.p,a.n);

  for(i=0;(i<a.n)&&(a.p[i]>=0);i++);
  r1 = i;
  for(i++;(i<a.n)&&(a.p[i]>=0);i++);
  r2 = i;
  for(i++;(i<a.n)&&(a.p[i]>=0);i++);
  r3 = i;

  for(i=0;(i<a.n)&&(a.pinv[i]>=0);i++);
  c1 = i;
  for(i++;(i<a.n)&&(a.pinv[i]>=0);i++);
  c2 = i;
  for(i++;(i<a.n)&&(a.pinv[i]>=0);i++);
  c3 = i;

  p[r1] = c1;  p[r2] = c2;  p[r3] = c3;
  obj[0] = QAPobjective(q,p,a.n);
  p[r1] = c1;  p[r2] = c3;  p[r3] = c2;
  obj[1] = QAPobjective(q,p,a.n);

  p[r1] = c2;  p[r2] = c1;  p[r3] = c3;
  obj[2] = QAPobjective(q,p,a.n);
  p[r1] = c2;  p[r2] = c3;  p[r3] = c1;
  obj[3] = QAPobjective(q,p,a.n);

  p[r1] = c3;  p[r2] = c1;  p[r3] = c2;
  obj[4] = QAPobjective(q,p,a.n);
  p[r1] = c3;  p[r2] = c2;  p[r3] = c1;
  obj[5] = QAPobjective(q,p,a.n);

  int best = 0;
  for(i=1;i<6;i++) 
    {
      if(obj[i] < obj[best])
	best = i;
    }

  obj_save = obj[best];
  for(i=0;i<a.n;i++)
    p_save[i] = p[i];

  // yuck
  switch(best) {
  case 0:
    p_save[r1] = c1;  p_save[r2] = c2;  p_save[r3] = c3;  
    break;
  case 1:
    p_save[r1] = c1;  p_save[r2] = c3;  p_save[r3] = c2;
    break;
  case 2:
    p_save[r1] = c2;  p_save[r2] = c1;  p_save[r3] = c3;
    break;
  case 3:
    p_save[r1] = c2;  p_save[r2] = c3;  p_save[r3] = c1;
    break;
  case 4:
    p_save[r1] = c3;  p_save[r2] = c1;  p_save[r3] = c2;
    break;
  case 5:
    p_save[r1] = c3;  p_save[r2] = c2;  p_save[r3] = c1;
    break;
  }


  delete [] p;
  return;

}


/*
============================================================

  param = pick_param(...);

  select the appropriate branching strategy for this node and return
  a pointer to the corresponding BNBParameters object.  No memory
  is allocated.

============================================================
 */
double root_qpb_bound(QAP *q, BNBParameters *param)
{
  QAPAssignment root(q->A->m);
  return node_qpb_bound(q, root, param);
}

/*
  node_qpb_bound(q, node, param): the node's QPB bound with param's iteration
  budget, cold and run to that budget (no early exit at an incumbent), as the
  root's. The estimator scores children with it (QAP_EST_CHILD_QPB).
*/
double node_qpb_bound(QAP *q, const QAPAssignment &node, BNBParameters *param)
{
  QAP *qr = new QAP(q->A->m);
  reduceQAP(q, qr, node);
  const int n = qr->A->m;
  MAT *X = m_get(n, n), *U = m_get(n, n);
  QPBParameters qpbp;
  qpbp.shift = qr->shift;
  qpbp.inc = 1.0e100;          // no early exit: the full iteration budget, as at the root of a run
  qpbp.maxier = param->maxier_bnd;
  qpbp.maxier_nofathom = param->maxier_nofathom;
  qpbp.step = param->param_step;
  qpbp.save_best = true;
  qpbp.feasible = true;
  qpbp.improve = false;
  double bound;
  init_X(X, n);
  if (param->which_bound == PB_BND || param->which_bound == QP_BND)
    bound = qpbnd(qr->A, qr->B, qr->C, X, U, &qpbp);
  else
    bound = qpbnd_parametric(qr->A, qr->B, qr->C, X, U, &qpbp);
  m_free(X); m_free(U);
  delete qr;
  return bound;
}

BNBParameters *pick_param(const QAPAssignment &node,double root,double opt,
			  BNBParameters *params,int &i,double &rel_gap,
			  int nlevel)
{
  double bnd;
  BNBParameters *param;

  bnd = std::max(node.bound, node.predicted_bound);

  rel_gap = computeRelativeGap(opt,root,bnd);

  for(i=0;(i<nlevel-1)&&(rel_gap <= params[i].relative_gap);i++);
  for(;(i<nlevel-1)&&(node.depth > params[i].depth);i++);

  /*
  i=0;
  while((i<nlevel)&&(rel_gap > params[i].relative_gap)||
	(node.depth < params[i].depth))
    i++;
  i--;
  */

  if(node.depth==0) i = 0;
  param = &(params[i]);

  /*

  if(1)
    std::cout.form("depth = %d  (%f-%f)/(%f-%f) = %f, rule %d\n",node.depth,opt,
	      node.predicted_bound,opt,root,
	      (opt-node.predicted_bound)/(opt-root),i);
  */
  return param;
}


/*
============================================================
 init_X_warm(node, X);

 Starting point for node's Frank-Wolfe bound: its parent's X with the
 row and column the node fixed removed (init_X_from_parent), when the
 node carries one (see WarmStart in assign.h) and differs from that
 parent by exactly one assignment; otherwise the uniform matrix.
 Fathomed nodes need far fewer iterations from there.
============================================================
 */
static void init_X_warm(const QAPAssignment &node, MAT *X)
{
  int di, dj;
  if (node.warm && (int)node.warm->X->m == (int)X->m + 1 &&
      warm_child_offsets(node, di, dj))
    init_X_from_parent(X, node.warm->X, di, dj);
  else
    init_X(X, X->m);
}

void log_matrix(BNBParameters *p, const char *data, MAT *U)
{
  if (p->log_file) {
    std::ofstream outfile;
    outfile.open(p->log_file, std::ios_base::app);
    outfile << data << "|";
    if (!p->log_prefix.empty()) {
      outfile << p->log_prefix << "|";
    }
    write_matrix_flat(outfile, U->me, U->m, U->n, '|');
    outfile << std::endl;
  }
}


/*
============================================================

 bnb(q,stack,soln,stats,max_CPU,max_bnds,params,nlevel,
     max_depth, dive);

 Solve a quadratic assignment problem q using a branch-and-
 bound algorithm.  See qap.h for a description of the 
 format of the QAP data structure q.

 soln may contain an initial feasible point to the QAP,
 along with an associated objective value.  Upon return
 from bnb(), it will contain the optimal solution to the
 QAP.

 stats contains information about the number of nodes 
 processed, see stats.h for more info.

 max_CPU, max_bnds, max_returned_depth: unused. They stopped the search
          early in the old MW (master-worker) build, whose code paths were
          removed in Nov 2026; -t and -d are the standalone equivalents.

 params: An array of BNBParameters structures.  params[i]
         contains branching rules and parameters to be used
         for a certain section of the tree.

 nlevel: size of params

 max_depth: if nonnegative, do not process any node deeper
            than max_depth.  A list of nodes of depth max_depth
            will be returned in stack.

 dive: if true, perform a single 'dive' down the tree, i.e.
       rather than adding all children to the todo list, 
       randomly select one.  Used to estimate size of branch
       and bound tree.

============================================================
 */
void bnb(QAP *q,Node *&stack,QAPSolution *s,QAPStatistics *stats,
         int max_CPU, int max_computed_bounds,
	 BNBParameters *params, int nlevel, int max_depth,
	 bool dive, int max_returned_depth)
{
  int i,j;

  int kids, strat;
  int loc_in_row, loc_kept;
  int *p;
  int n = q->A->m, m;
  double obj, bound, rel_gap;
  bool use_J,reorder;

  BNBParameters *param;
  QAPAssignment a(n),kid[n],node;
  QPBParameters *qpbp;    
  BranchParameters *bp = new BranchParameters();
  
  QAP *qr;
  MAT *X,*U;

  Node *too_deep = NULL; // list of nodes that were too deep to process.

  double factor = params->est_factor;

  double val, sum_of_scores, sum_so_far, importance;

  // ************ initialization **********************
  if (max_depth < 0)
    max_depth = 100000;

  {
    QAPStatistics::ctr_type fw0 = stats->fw_iter;
    stats->start();                    // (which zeroes fw_iter)
    if (bnb_resumed) stats->fw_iter = fw0;
  }
  const double session_start = stats->total_time;
  double next_checkpoint = stats->total_time + bnb_checkpoint_every;
  bnb_stopped = false;

  qpbp = new QPBParameters();
  qpbp->compute_lapU = false;  
  qpbp->lapU = 0.0;   qpbp->lap_scale = 1.0;  
  qpbp->save_best = true;
  qpbp->feasible = true;

  reorder = false;

  X = m_get(n,n);
  U = m_get(n,n);
  p = new int[n];
  qr = new QAP(n);

  static const char *node_trace_file = *setting_s("QAP_NODE_TRACE") ? setting_s("QAP_NODE_TRACE") : NULL;
  const char *trace = dive ? NULL : node_trace_file;   // node_trace above

  // *********** branch and bound *********************
  while (stack != NULL)
    {
      // Checkpoints and the time limit are taken here, before the next node
      // is popped, so a saved stack never loses a node.
      if (bnb_state_file) {
	if (bnb_stop_requested ||
	    (bnb_time_limit > 0 &&
	     stats->total_time - session_start >= bnb_time_limit)) {
	  while (too_deep != NULL) {         // keep nodes set aside by -d
	    list_head_insert(stack, too_deep->data);
	    list_head_remove(too_deep);
	  }
	  write_state(bnb_state_file, stack, s, stats);
	  bnb_stopped = true;
	  break;
	}
	if (bnb_checkpoint_every > 0 && stats->total_time >= next_checkpoint) {
	  // the nodes set aside by -d belong to the saved state too (the stop
	  // path above moves them for good; here they go back afterwards so
	  // the run continues unchanged, in the same order)
	  int moved = 0;
	  for (Node *t = too_deep; t != NULL; t = t->link) {
	    list_head_insert(stack, t->data);
	    moved++;
	  }
	  write_state(bnb_state_file, stack, s, stats);
	  for (; moved > 0; moved--) list_head_remove(stack);
	  next_checkpoint = stats->total_time + bnb_checkpoint_every;
	}
      }
      if (bnb_incumbent_file) {
	static long inc_tick = 0;
	if (bnb_incumbent_poke || inc_tick++ % std::max(1, bnb_incumbent_every) == 0) {
	  bnb_incumbent_poke = 0;
	  read_incumbent_file(s, n);
	}
      }

      pop(stack, node, stats);
      stats->startIteration(node.depth);


      if (node.depth > max_depth) {
	if (save_too_deep) {
	    list_head_insert(too_deep,node);
	}
	continue;
      }

      // It may happen that the incumbent value was updated
      // since this node was put on the stack.  Check to see if the
      // new incumbent value is low enough to fathom this node: by the
      // bound it inherited or by the one its parent predicted for it
      // (parent bound + U_ij, a valid lower bound; branch.C fathomed on it
      // against the incumbent of that time).
      if (std::max(node.bound, node.predicted_bound) > s->getObjective() - DELTA) {
	//std::cout << "Fathomed due to updated incumbent (" 
	//     << s->getObjective() << ")" << std::endl;
	stats->anotherDiscard(node.depth);
	if (trace) node_trace(trace, node, 'P', NAN, NAN, NAN, s->getObjective() - DELTA, stats->ier_start_time);
	continue;
      }

      // determine how far down the tree we are, and choose
      // the appropriate parameters object.
      param = pick_param(node,stats->root_bound,s->getObjective(),
			 params,strat,rel_gap, nlevel);

      if (!dive) {
	stats->updateRelativeGap(node.depth,rel_gap);
	stats->anotherNode(node.depth,strat);
      }
      else {
	/*	std::cout << "depth = " << node.depth
	     << ", rel gap = " << rel_gap 
	     << ", factor = " << factor << std::endl;
	*/
	stats->updateRelativeGap(node.depth,rel_gap,factor);
	stats->anotherNode(node.depth,strat,factor);
      }

      if (stats->node % PRINT_MESSAGE_EVERY == 0) {
	print_time();
        std::cout << "nodes = " << stats->node << "  "
             << "stack size = " << stats->stack_size << "  "
             << "cpu time = " << stats->total_time << "  "
             << std::endl;
      }

      /*
      if(node.depth >= 0) {
	std::cout << "*** Node #" << stats->node 
		  << ", Level = " << node.n - node.nfix 
		  << ", Depth = " << node.depth
		  << "  stack size = " << stats->stack_size 
		  << std::endl;
	node.print(std::cout,false);
      }
      */

      // three or fewer free facilities: enumerated by one of the three below
      if (trace && node.n - node.nfix <= 3)
	node_trace(trace, node, 'E', NAN, NAN, NAN, s->getObjective() - DELTA, stats->ier_start_time);

      // If the assignment corresponds to a permutation, there is no
      // need to compute a bound: just compute the objective value
      // corresponding to the permutation, update, and continue.
      if (node.isPermutation()) {
	stats->anotherEnumeration();
	obj = QAPobjective(q,node);
	s->update(obj,node.p);
	
	continue;
      }

      if (node.n - node.nfix < 3) {
	stats->anotherEnumeration();
	solveSmallQAP(q,node,obj,p);
	s->update(obj,p);
	continue;
      }

      // If the assignment has only three remaining unassigned variables,
      // then we can enumerate all six possible solutions and pick the one
      // with the best objective value.
      if (node.n - node.nfix == 3) {
	stats->anotherEnumeration();
	solveSize3QAP(q,node,obj,p); 
	s->update(obj,p);
	/*
	  node.print(std::cout,false);
	  std::cout << "  ";	  write_permutation(std::cout,p,n);	  std::cout << std::endl;
	*/
	continue;
      }

      // If k assignments have already been made, then we can
      // reduce the problem of computing a bound on (A,B,C) to
      // the problem of computing a bound on (A',B',C') where
      // (A',B',C') are (n-k) x (n-k) matrices.

      reduceQAP(q, qr, node);
#ifdef HAVE_EVB3
      if(param->which_bound == EVB3_BND) {
	use_EVB3(qr);
      }
#endif

      m  = qr->A->m;             // m = size of reduced QAP = n - k
      X = m_resize(X,m,m);
      U = m_resize(U,m,m);

      // ************* bound computation *************

      qpbp->shift = qr->shift;
      qpbp->inc = s->getObjective();
      qpbp->cutoff_slack = DELTA;   // this node is fathomed at inc - DELTA: FW may stop there

      qpbp->maxier = param->maxier_bnd;
      qpbp->maxier_nofathom = param->maxier_nofathom;
      // Patience only where the rule scores children with their own bounds
      // (strong, lookahead). With rule 1 or 2, U is the only thing that fixes
      // children out, so those nodes keep their full iteration budget. Never at
      // the root: its bound sets the relative gaps that pick_param uses for
      // every node, and it is a single node.
      qpbp->nofathom_patience =
	(node.depth > 0 &&
	 (param->rule == BRANCH_LOOKAHEAD || param->rule == BRANCH_LOOKAHEAD_ECC ||
	  param->rule == BRANCH_SIZE_LOOKAHEAD || param->rule == BRANCH_STRONG))   // (not rules 9 and 11, as before)
	? fw_nofathom_patience : 0;
      qpbp->step = param->param_step;
      qpbp->fw_iter = 0;
      qpbp->improve = false;

      use_J = false;
      switch(param->which_bound) {

      case PB_BND:
	init_X(X,m);
	bound = qpbnd(qr->A,qr->B,qr->C,X,U,qpbp);
	break;

      case QP_BND_IMP:
	qpbp->improve = true;    // drop thru to QP_BND_PARAM
      case QP_BND_PARAM:
      case EVB3_BND:
	init_X_warm(node, X);
	bound = qpbnd_parametric(qr->A,qr->B,qr->C,X,U,qpbp);

	break;
      case QP_BND:

	init_X(X,m);
	bound = qpbnd(qr->A,qr->B,qr->C,X,U,qpbp);
	break;
      case QP_GLB_BND:

	init_X(X,m);
	bound = qp_glb_bnd(qr->A,qr->B,qr->C,X,U,qpbp);
	break;

      case GLB_BND:

	use_J = true;
	bound = glbnd(qr->A,qr->B,qr->C,U,qr->shift);
	break;
      }


      if (params->log_file) {
	log_matrix(params, "U|_", U);
	log_matrix(params, "X|_", X);
      }

      /*
      if((node.depth >= 8)&&(node.p[0]==11)) {
	printf("%d Bnd = %.2f, Parent = %.2f, Predicted = %.2f, Depth = %d\n",
	       strat,bound,node.bound,node.predicted_bound,node.depth);
      }
      */
      node.bound = std::max(std::max(bound, node.bound), node.predicted_bound);
      if (node.depth == 0) stats->root_bound = bound;

      // ************** DNN bound (-x) **************
      // A much stronger, much more expensive bound for nodes near the top
      // that QPB cannot fathom (see dnn.h, experiments/dnn_bound). It is used
      // only to fathom and in node.bound: branch() below still gets the QPB
      // bound, since bound + U_ij is only valid with the QPB value and U.
      // (node.bound also feeds pick_param, the children's inherited bounds and
      // some branching scores, so the search differs from a QPB-only run even
      // where the DNN bound does not fathom.) Skipped until there is a real
      // incumbent: against 1e100 nothing fathoms and every call runs to its limit.
      bool dnn_fathomed = false, dnn_ran = false;
      double dnn_lb = NAN, cut_lb = NAN;   // for the node trace (NAN: not run)
      char dnn_fate = 0;                   // 'D' or 'C' when one of them fathomed
      void *dnn_keep = NULL;   // this node's DNN state, for its children
      std::vector<double> dnn_xbar;   // its primal marginals, for rule 8
      std::vector<double> sb_xbar;    // the same for strong branching's shortlist: dnn_xbar keeps its rule 8/9 meaning (est.xbar reads it)
      std::string dnn_pool_out;       // its cut pool for its children (QAP_DNN_POOL)
      // QAP_DNN_EXT=k: below dnn_max_depth a node whose parent's DNN bound ran
      // and did not fathom keeps the DNN bound, up to k levels down; under a
      // fathomed or a QPB-only node nothing changes. The flag travels with the
      // parent's warm start and is kept in state files (version 4). Without it a
      // last-level miss hands its whole subtree to QPB alone (580,000 nodes
      // under two depth-7 misses in the laptop nug30 run; Goux's D8).
      static const int dnn_ext = (int)setting_i("dnn.ext");
      const int dnn_ext_in = node.warm ? node.warm->dnn_ext : 0;
#ifdef HAVE_DNN
      // node.bound, not the raw QPB value: a node the inherited or predicted
      // bound already fathoms needs no DNN solve
      if (node.bound <= s->getObjective() - DELTA && m >= 2 && s->getObjective() < 1e99 &&
	  node.depth >= dnn_min_depth && (node.depth <= dnn_max_depth || dnn_ext_in > 0)) {
	const double inc = s->getObjective();
	const double gap = (inc - node.bound) / std::max(inc - stats->root_bound, 1e-9);
	if (gap <= dnn_max_gap) {
	  DNNParams dp;
	  // giving up early on a node that would fathom costs its whole subtree
	  dp.hopeless_after = dnn_hopeless_after;
	  dp.hopeless_after_warm = dnn_hopeless_after_warm;
	  // The DNN parameters come from the settings registry (settings.C), whose
	  // defaults are the nug30 record recipe of Nov 7 2026 (experiments/
	  // nug30_solve/README.md; RUNNING.md "The nug30 record setting"; the old
	  // defaults, for reproducing earlier controls: gamma1 0, gamma 1.6, cheb 2,
	  // tight_lam 0, gu_zone 0, beta 0.3, refresh 20, warm_y 0, ext 0).
	  // Peaceman-Rachford first dual step and Chebyshev filter degree of the
	  // subspace eigensolver (experiments/eigensolver); tight lam_hi for the
	  // filter (wil50_feasibility/solvers/accel); the gap-ratio give-up rule
	  // (wil50_feasibility/tuning); a give-up within GU_ZONE of the cutoff
	  // confirmed 100 iterations later (Goux's D6); fast ADMM momentum with
	  // Goux's safeguards; the ADMM penalty (0.21 = Goux's 0.3 x 0.7; dnn.py's
	  // is 1); a full eigendecomposition every REFRESH iterations.
	  dp.gamma1 = setting_d("dnn.gamma1");
	  dp.gamma = setting_d("dnn.gamma");
	  dp.cheb_degree = (int)setting_i("dnn.cheb");
	  dp.tight_lam = (int)setting_i("dnn.tight_lam");
	  dp.hopeless_gap_ratio = setting_d("dnn.gap_ratio");
	  dp.hopeless_zone = setting_d("dnn.gu_zone");
	  dp.momentum = setting_d("dnn.momentum");
	  dp.beta = setting_d("dnn.beta");
	  dp.refresh = (int)setting_i("dnn.refresh");
	  // cut phase (QAP_DNN_CUT_ZONE, experiments/wil50_feasibility/stronger_bounds):
	  // when the uncut bound ends within this fraction of |incumbent| of the
	  // cutoff, regional triangle cuts from the node's own iterate, rounds of
	  // QAP_DNN_CUT_ITERS iterations with QAP_DNN_CUT_K new cuts each, Polyak
	  // step toward best + QAP_DNN_CUT_DELTA, stopping at the cutoff. Regions:
	  // the prefixes of the QAP_DNN_CUT_GRID=R:C grid over the original indices
	  // of side QAP_DNN_CUT_SIDE (0: the first matrix; wil50 5:10, nug30 5:6
	  // on side 1). Every value is certified; the children keep the uncut
	  // multiplier.
	  static const double cut_zone = setting_d("cut.zone");
	  // QAP_DNN_CUT_MAXDEPTH: run the cut phase only at nodes of at most this
	  // depth (default: every DNN depth); on nug30 the depth-2 phases pay and
	  // the depth-3 ones do not (experiments/wil50_feasibility/tuning, refine/)
	  static const int cut_max_depth = (int)setting_i("cut.maxdepth");
	  // warm start from the parent's final multiplier, when the parent's
	  // DNN bound ran and missed and this node fixes one more facility
	  DNNWarm start, *save = (dnn_warm || param->rule == BRANCH_DNN_XBAR || param->rule == BRANCH_XBAR_LOOKAHEAD || param->rule == BRANCH_SIZE_XBAR_LOOKAHEAD || cut_zone > 0) ? new DNNWarm : NULL;
	  const DNNWarm *sp = NULL;
	  int di, dj;
	  // QAP_DNN_WARM_Y=2 (default; experiments/wil50_feasibility/warm_y): the
	  // child also starts from the parent's final Y conditioned on its new
	  // assignment (1: restricted); 0 the parent's Z only. Falls back to Z
	  // only when the parent's Y is missing.
	  static const int warm_y = (int)setting_i("dnn.warm_y");
	  // sb.reuse = 2: the node's own state as its parent's strong branching left it (sb.iters iterations from
	  // the parent's state, under the same pool), in place of the parent's
	  bool own_start = false;
	  if (dnn_warm && node.warm && node.warm->sb_own) {
	    SBStates &own = *(SBStates *)node.warm->sb_own;
	    int r = -1;
	    for (int z = 0; z < n; z++) if (node.warm->p[z] <= NONE && node.p[z] > NONE) { if (r < 0) r = z; else { r = -2;  break; } }
	    SBStates::iterator it = r >= 0 ? own.find(std::make_pair(r, (int)node.p[r])) : own.end();
	    if (it != own.end()) {
	      if (it->second.m == m && !it->second.Z.empty()) {
		std::swap(start, it->second);
		sp = &start;
		dp.warm_primal = start.Y.empty() ? 0 : 1;
		own_start = true;
	      }
	      own.erase(it);
	    }
	  }
	  if (!own_start && dnn_warm && node.warm && node.warm->dnn &&
	      ((DNNWarm *)node.warm->dnn)->m == m + 1 && warm_child_offsets(node, di, dj)) {
	    const DNNWarm &pw = *(DNNWarm *)node.warm->dnn;
	    if (warm_y > 0 && dnn_warm_child(pw, di, dj, start, warm_y) && !start.Y.empty()) {
	      sp = &start;
	      dp.warm_primal = 1;
	    } else if (dnn_warm_child(pw, di, dj, start)) {
	      sp = &start;
	    }
	  }
	  // QAP_DNN_POOL=1 (experiments/pool_inheritance, wil50_feasibility/
	  // pool_search): a node whose cut phase ran hands its cut pool (the
	  // cuts with a positive multiplier in the solve its children start from,
	  // at those multipliers) to its children with that solve's state. A child
	  // with a pool solves with it frozen in place of the uncut solve (same
	  // iteration limit and give-up rule); its cut phase, if it runs, starts
	  // from the pool and that solve, and hands on its own pool; without a cut
	  // phase the child hands on the inherited pool. The pool travels in state
	  // files (the DNN state does not). QAP_DNN_POOL_CHECK=K checks each
	  // assembled term on K random permutations; QAP_DNN_TRACE=file appends a
	  // line per DNN node.
	  static const int dnn_pool = (int)setting_i("pool.on");
	  static const int pool_check = (int)setting_i("QAP_DNN_POOL_CHECK");
	  static const char *dnn_trace = *setting_s("QAP_DNN_TRACE") ? setting_s("QAP_DNN_TRACE") : NULL;
	  static const int dnn_trace_hist = (int)setting_i("QAP_DNN_TRACE_HIST");
	  static const int cut_side = (int)setting_i("cut.side");
	  std::vector<int> free_orig, other_orig, fixed_at(n, -1);
	  for (int a = 0; a < n; a++) {
	    if ((cut_side == 0 ? node.p[a] : node.pinv[a]) == NONE) free_orig.push_back(a);
	    if ((cut_side == 0 ? node.pinv[a] : node.p[a]) == NONE) other_orig.push_back(a);
	    else fixed_at[a] = cut_side == 0 ? node.pinv[a] : node.p[a];
	  }
	  DNNPool pool_in, pool_mid;
	  bool have_pool = dnn_pool && node.warm && !node.warm->dnn_pool.empty() &&
	    dnn_pool_decode(node.warm->dnn_pool, pool_in) && pool_in.side == cut_side && !pool_in.cuts.empty();
	  int pool_kept = 0, pool_dropped = 0;
	  // QAP_DNN_POOL_CP=1 (roadmap/admm/cpadmm, "In the search"): a pooled child's
	  // first solve in CP form (dnn_cp_bound with DNNCPParams::child): the inherited
	  // pool inside the PRSM's Y-step from nu = mu / (scale beta) instead of frozen
	  // at mu in the objective; it hands on (and a cut phase starts from) the cuts
	  // with nu > 0 at its final mu_D. Either side; off by default
	  static const int pool_cp = (int)setting_i("pool.cp");
	  bool pool_cp_ran = false;
	  DNNResult r;
	  if (have_pool) {
	    DNNCutParams pc;
	    pc.side = cut_side; pc.pool_in = &pool_in; pc.pool_out = &pool_mid;
	    pc.other_orig = &other_orig; pc.fixed_at = &fixed_at; pc.pool_check = pool_check;
	    if (pool_cp) {
	      DNNCPParams cpp;
	      cpp.child = 1; cpp.nu_from_pool = 1;
	      r = dnn_cp_bound(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp, free_orig, n, pc, cpp, sp, save,
	                       &pool_kept, &pool_dropped);
	      pool_cp_ran = pool_kept > 0 && cpp.pool_final > 0;   // not when it ran dnn_pool_bound instead
	    } else
	      r = dnn_pool_bound(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp, free_orig, n, pc, sp, save,
	                         &pool_kept, &pool_dropped);
	    if (pool_kept == 0) have_pool = false;
	  } else
	    r = dnn_bound(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp, sp, save);
	  // tai_solves (pool_retry.patch): a pooled first solve can fail outright: its frozen pool no longer fits the
	  // child and the certified value ends far below the bound the node inherited (tai35b, depth 7: -3.1e11
	  // against 2.8e8), or there is no certificate at all (-inf). Such a node was then outside cut.zone, got
	  // no phase, and handed the failed state and pool to its children, none of which certified either.
	  // When the pooled solve ends unfathomed more than 1% of |incumbent| below the inherited bound, solve the
	  // node again without the pool (the plain first solve from the parent's state); the phase then starts
	  // from that solve with no inherited pool. The iterations and CPU of the failed solve are kept in the counts.
	  // dnn.retry = 1 turns both retries on (off by default: cognac's behaviour, and the settings record shows
	  // it); each one is in the DNN trace as "retry S rlb X" (S: 1 without the pool, 2 cold, 3 both; X the
	  // first failed bound), since the line's warm and pool fields describe the node, not the solve that counted.
	  static const int dnn_retry = (int)setting_i("dnn.retry");
	  int retry_steps = 0;
	  double retry_lb = 0;
	  if (dnn_retry && have_pool && r.status != DNN_FATHOMED && !(r.lb >= node.bound - 0.01 * std::max(1.0, fabs(inc)))) {
	    const DNNResult failed = r;
	    retry_steps |= 1; retry_lb = failed.lb;
	    r = dnn_bound(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp, sp, save);
	    r.iterations += failed.iterations; r.cpu += failed.cpu;
	    have_pool = false; pool_cp_ran = false; pool_kept = 0;
	    static long retries = 0;
	    if (++retries <= 20) std::cerr << "pool retry: depth " << node.depth << ", pooled first solve " << failed.lb
	                                   << " against the inherited " << node.bound << "; without the pool " << r.lb << std::endl;
	  }
	  // ... and when the solve from the parent's state fails the same way with no pool in it (tai35b's second
	  // route, depth 7: -inf and -2.2e11 after the retry above), the parent's state itself does not fit the
	  // child: solve the node cold.
	  if (dnn_retry && sp && r.status != DNN_FATHOMED && !(r.lb >= node.bound - 0.01 * std::max(1.0, fabs(inc)))) {
	    const DNNResult failed = r;
	    if (!retry_steps) retry_lb = failed.lb;
	    retry_steps |= 2;
	    dp.warm_primal = 0;
	    r = dnn_bound(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp, NULL, save);
	    r.iterations += failed.iterations; r.cpu += failed.cpu;
	    have_pool = false; pool_cp_ran = false; pool_kept = 0;
	    static long cold = 0;
	    if (++cold <= 20) std::cerr << "cold retry: depth " << node.depth << ", warm first solve " << failed.lb
	                                << " against the inherited " << node.bound << "; cold " << r.lb << std::endl;
	  }
	  dp.warm_primal = 0;   // the cut phase below sets its own
	  DNNWarm *cut_state = NULL;   // the cut phase's state for the children (QAP_DNN_POOL)
	  DNNCutResult cr_trace;
	  bool cut_ran = false, cut_cp = false;
	  dnn_ran = true;
	  dnn_lb = r.lb;
	  stats->anotherDNN(node.depth, r.status == DNN_FATHOMED, r.status == DNN_HOPELESS,
	                    r.iterations, r.cpu);
	  node.bound = std::max(node.bound, r.lb);
	  if (r.status == DNN_FATHOMED) { dnn_fathomed = true; dnn_fate = 'D'; }
	  if (!dnn_fathomed && cut_zone > 0 && node.depth <= cut_max_depth && save && save->m == m && r.lb > -HUGE_VAL &&
	      (inc - DELTA) - r.lb <= cut_zone * std::max(1.0, fabs(inc))) {
	    DNNCutParams cp;
	    // every value from the settings registry (settings.C has the ranges
	    // and one-line descriptions; the defaults are DNNCutParams's)
	    if (const char *e = setting_s("cut.grid"); *e) sscanf(e, "%d:%d", &cp.grid_rows, &cp.grid_cols);
	    // cut.regions = FILE: arbitrary regions, one per line, original indices of cut.side
	    // (experiments/bound_lab/regions: the cluster and line-prefix regions of tai*b)
	    {
	      static const std::vector<std::vector<int>> region_sets = [] {
	        std::vector<std::vector<int>> out;
	        const char *e = setting_s("cut.regions");
	        if (!*e) return out;
	        FILE *f = fopen(e, "r");
	        if (!f) { std::cerr << "cut.regions: cannot read " << e << std::endl; exit(2); }
	        char line[1 << 14];
	        while (fgets(line, sizeof line, f)) {
	          if (char *h = strchr(line, '#')) *h = 0;
	          std::vector<int> r; char *q = line;
	          for (;;) { char *end; long x = strtol(q, &end, 10); if (end == q) break; r.push_back((int)x); q = end; }
	          if (!r.empty()) out.push_back(r);
	        }
	        fclose(f);
	        if (out.empty()) { std::cerr << "cut.regions: no regions in " << e << std::endl; exit(2); }
	        return out;
	      }();
	      cp.regions = region_sets;
	    }
	    cp.side = (int)setting_i("cut.side");
	    cp.rounds = (int)setting_i("cut.rounds");
	    cp.iters = (int)setting_i("cut.iters");
	    cp.kcuts = (int)setting_i("cut.k");
	    cp.kcuts5 = (int)setting_i("cut.k5");   // 5-point count inequalities per round (0)
	    cp.kcuts7 = (int)setting_i("cut.k7");   // local-7 inequalities per round (0)
	    cp.sub7 = (int)setting_i("cut.sub7");   // random 7-subsets per region and round (1000)
	    // box (count) inequalities per round, QAP_DNN_CUT_KBOX=K[:QMAX] (0)
	    if (const char *e = setting_s("cut.kbox"); *e) {
	      cp.kbox = atoi(e);
	      if (const char *c = strchr(e, ':')) cp.box_qmax = atoi(c + 1);
	    }
	    cp.delta = setting_d("cut.delta");
	    // stop rule: after QAP_DNN_CUT_STALL rounds (3), stop when the gap
	    // exceeds 3x the gain of the last that many rounds (0 = off)
	    cp.stall_rounds = (int)setting_i("cut.stall");
	    // primal gate (wil50_feasibility/trims): QAP_DNN_CUT_PGATE=R:M stops the
	    // phase after round R when its best primal is more than M below the
	    // cutoff (0 = off; the replay on 88 logged phases supports 4:20)
	    if (const char *e = setting_s("cut.pgate"); *e) {
	      cp.pgate_rounds = atoi(e);
	      if (const char *c = strchr(e, ':')) cp.pgate_margin = atof(c + 1);
	    }
	    // the dual method's two fixes (research_bound_quality.md, measured in
	    // stronger_bounds/dual): the Polyak target best + delta, uncapped, so
	    // the step does not vanish at the cutoff (QAP_DNN_CUT_NOCAP=0 restores
	    // the cap), and a quiet round of QAP_DNN_CUT_FREEZE iterations (600;
	    // 0 = off) with the multipliers frozen when the phase ends unfathomed
	    // with its primal above the cutoff, so the certificate catches up
	    cp.cap_at_cutoff = setting_i("cut.nocap") ? 0 : 1;
	    cp.freeze_iters = (int)setting_i("cut.freeze"); cp.freeze_if_primal_above = 1;
	    // QAP_DNN_CUT_WARMY=1 (roadmap/convergence2): every cut round and the
	    // quiet round restart from the previous round's Y as well as its Z
	    // (dnncuts -warmY; same_node_continuation). Off by default: today each
	    // round restarts from Y = e0 e0', and the certificate spends the first
	    // part of every round rebuilding it
	    cp.warm_primal = setting_i("cut.warmy") ? 1 : 0;
	    // QAP_DNN_CUT_DAMP1=F[:G]: the first Polyak step of a phase that
	    // starts from an inherited pool is F times the usual one, its later
	    // steps G times (1 = off; pipeline_ab/README.md)
	    if (const char *e = setting_s("cut.damp1"); *e) {
	      cp.damp1 = atof(e);
	      if (const char *c = strchr(e, ':')) cp.damp_rest = atof(c + 1);
	    }
	    // QAP_DNN_CUT_EQUIP=G:R (tail_probe/README.md, "equip phases"): a phase
	    // whose uncut value is more than G below the cutoff cannot fathom (no
	    // phase has gained more than 143) and runs only to equip the children
	    // with a pool: at most R Polyak rounds (default 3). Off by default.
	    if (const char *e = setting_s("cut.equip"); *e) {
	      double gap_min = atof(e); int eq_rounds = 3;
	      if (const char *c = strchr(e, ':')) eq_rounds = atoi(c + 1);
	      if (gap_min > 0 && eq_rounds > 0 && (inc - DELTA) - r.lb > gap_min && eq_rounds < cp.rounds) cp.rounds = eq_rounds;
	    }
	    // cut.giveup = T:G,T:G,... (CP form; review_nov10/phase_stop): from iteration T the
	    // phase stops when its gap to the cutoff is still above G
	    // cut.giveup_depth = D: the give-up rule only at depth >= D, so that the phases above D run on to equip their subtrees
	    if (const char *e = setting_s("cut.giveup"); *e && node.depth >= (int)setting_i("cut.giveup_depth")) {
	      for (const char *p = e; *p; ) {
	        char *q; long T = strtol(p, &q, 10);
	        if (q == p || *q != ':') { std::cerr << "cut.giveup: expected T:G,T:G,... got '" << e << "'" << std::endl; exit(2); }
	        double G = strtod(q + 1, &q);
	        cp.giveup.push_back({(int)T, G});
	        if (*q == ',') q++; else if (*q) { std::cerr << "cut.giveup: expected T:G,T:G,... got '" << e << "'" << std::endl; exit(2); }
	        p = q;
	      }
	    }
	    // cut.handover = N0:A:B[:PHI[:W[:P[:KAPPA]]]] (CP form; experiments/bound_lab/tho40_search/stop): the phase
	    // stops when finishing at its present rate would cost more than its children would
	    if (const char *e = setting_s("cut.handover"); *e) {
	      double v[7] = {0, 0, 0, 1.5, 200, 2, 0};
	      int k = 0;
	      for (const char *p = e; *p && k < 7; k++) {
	        char *q; v[k] = strtod(p, &q);
	        if (q == p || (*q && *q != ':')) { std::cerr << "cut.handover: expected N0:A:B[:PHI[:W[:P[:KAPPA]]]] got '" << e << "'" << std::endl; exit(2); }
	        p = *q ? q + 1 : q;
	      }
	      if (k < 3 || v[0] < 0 || v[1] < 0 || v[2] < 0 || v[3] <= 0 || v[4] < 10 || v[5] < 1 || v[6] < 0) { std::cerr << "cut.handover: expected N0:A:B[:PHI[:W[:P[:KAPPA]]]] got '" << e << "'" << std::endl; exit(2); }
	      cp.ho_n0 = v[0]; cp.ho_a = v[1]; cp.ho_b = v[2]; cp.ho_phi = v[3]; cp.ho_w = (int)v[4]; cp.ho_p = v[5]; cp.ho_kappa = v[6];
	    }
	    if (cp.grid_rows == 0 && cp.regions.empty()) cp.prefix = true;
	    DNNPool pool_out;
	    if (dnn_pool && cp.side == cut_side) {
	      cp.pool_in = have_pool ? (pool_cp_ran ? &pool_mid : &pool_in) : NULL;   // QAP_DNN_POOL_CP: at mu_D
	      cp.pool_out = &pool_out;
	      cp.other_orig = &other_orig; cp.fixed_at = &fixed_at; cp.pool_check = pool_check;
	    }
	    // QAP_DNN_CUT_CP=k:K (roadmap/admm/cpadmm): the phase as one CP-ADMM solve
	    // (dnn_cut_cp) instead of the rounds: the pool inside the PRSM's Y-step,
	    // K new triangles separated every k iterations on its own iterate, from the
	    // inherited pool (its multipliers) plus round 0's QAP_DNN_CUT_K cuts on the
	    // first solve's Y, warm from its Z (and Y under QAP_DNN_CUT_WARMY), at most
	    // QAP_DNN_CUT_CP_ITERS iterations (default the rounds' ROUNDS x ITERS +
	    // FREEZE), stopped by the stall rule per check over STALL x ITERS
	    // iterations. QAP_DNN_CUT_CP_SWEEPS=S[:P]: Dykstra sweeps and passes per
	    // iteration (1:1). Off by default; regional triangles on either side
	    // (atomic cuts would run the rounds; bnbdrv never sets them)
	    if (const char *e = setting_s("cut.cp"); *e)
	      if (sscanf(e, "%d:%d", &cp.cp_every, &cp.cp_k) == 2 && cp.cp_every > 0 && cp.cp_k > 0) {
	        cut_cp = true;
	        cp.cp_iters = (int)setting_i("cut.cp_iters");
	        const char *f = setting_s("cut.cp_sweeps");
	        cp.cp_sweeps = atoi(f);
	        if (const char *c = strchr(f, ':')) cp.cp_passes = atoi(c + 1);
	        cp.cp_wc_gap = setting_d("cut.cp_wc_gap");
	        cp.cp_wc_deficit = setting_d("cut.cp_wc_deficit");
	        if (const char *x = setting_s("cut.cp_extrap"); *x)
	          sscanf(x, "%d:%lf:%d:%d", &cp.cp_extrap, &cp.cp_extrap_gamma, &cp.cp_extrap_guard, &cp.cp_extrap_mode);
	      }
	    if (cut_cp) {
	      // the CP form has no Polyak rounds, so the rounds-only settings do nothing in it
	      static bool warned = false;
	      if (!warned && (cp.kcuts5 || cp.kcuts7 || cp.kbox || cp.pgate_rounds || cp.damp1 != 1.0 || cp.damp_rest != 1.0 ||
			      setting_given("cut.delta") || setting_given("cut.nocap") ||
			      setting_given("cut.sub7"))) {
		warned = true;
		std::cerr << "warning: with QAP_DNN_CUT_CP the cut phase is one CP-ADMM solve, which ignores QAP_DNN_CUT_K5, K7,"
			  << " KBOX, SUB7, DELTA, NOCAP, PGATE and DAMP1 (rounds form only)" << std::endl;
	      }
	    }
	    DNNWarm *wc = new DNNWarm(*save);
	    DNNCutResult cr = cut_cp ? dnn_cut_cp(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp,
	                                          free_orig, n, cp, wc, r.lb, r.primal)
	                             : dnn_cut_rounds(qr->A, qr->B, qr->C, qr->shift, inc - DELTA, dp,
	                                              free_orig, n, cp, wc, r.lb, r.primal);
	    cut_ran = true; cr_trace = cr; cut_lb = cr.best_lb;
	    if (dnn_pool && cr.status != DNN_FATHOMED && !pool_out.cuts.empty() && wc->m == m) {
	      dnn_pool_out = dnn_pool_encode(pool_out);
	      cut_state = wc;
	    } else
	      delete wc;
	    stats->anotherCut(node.depth, cr.status == DNN_FATHOMED, cr.cpu);
	    node.bound = std::max(node.bound, cr.best_lb);
	    if (cr.status == DNN_FATHOMED) { dnn_fathomed = true; dnn_fate = 'C'; }
	  }
	  const bool xbar_rule = param->rule == BRANCH_DNN_XBAR || param->rule == BRANCH_XBAR_LOOKAHEAD ||
	    param->rule == BRANCH_SIZE_XBAR_LOOKAHEAD;
	  const bool xbar_sb = node.depth >= sb_min_depth && node.depth <= sb_max_depth;   // strong branching shortlists by them
	  if (save && !dnn_fathomed && save->m == m && (xbar_rule || xbar_sb)) {
	    // x_ij = Y_0,(ij) of the final primal iterate (row 0 of the lifted
	    // matrix, after the leading 1), m x m row-major in local indices;
	    // cut.xbar = 1: the cut phase's final iterate when a phase ran
	    static const int cut_xbar = (int)setting_i("cut.xbar");
	    const DNNWarm *xs = (cut_xbar && cut_state && cut_state->m == m && (int)cut_state->Y.size() >= m * m + 1) ? cut_state : save;
	    const int n1 = m * m + 1;
	    if (xbar_rule) dnn_xbar.assign(xs->Y.begin() + 1, xs->Y.begin() + n1);
	    if (xbar_sb) sb_xbar.assign(xs->Y.begin() + 1, xs->Y.begin() + n1);
	  }
	  if (have_pool && dnn_pool_out.empty() && !dnn_fathomed && !pool_mid.cuts.empty())
	    dnn_pool_out = dnn_pool_encode(pool_mid);   // no cut phase: hand on the inherited pool
	  if (cut_state && save && !dnn_fathomed) { *save = std::move(*cut_state); }
	  delete cut_state;
	  if (dnn_trace) {
	    if (FILE *tf = fopen(dnn_trace, "a")) {
	      fprintf(tf, "pid %d depth %d fixes", (int)getpid(), node.depth);
	      for (int a = 0; a < n; a++) if (node.p[a] != NONE) fprintf(tf, " %d:%d", a, (int)node.p[a]);
	      fprintf(tf, " | first lb %.4f primal %.4f status %s iters %d cpu %.2f warm %d pool %d kept %d dropped %d",
	              r.lb, r.primal, dnn_status_name(r.status), r.iterations, r.cpu, own_start ? 2 : sp ? 1 : 0,
	              have_pool ? 1 : 0, pool_kept, pool_dropped);
	      if (retry_steps) fprintf(tf, " retry %d rlb %.4f", retry_steps, retry_lb);
	      if (pool_cp_ran) fprintf(tf, " pcp 1 handed %zu", pool_mid.cuts.size());
	      fprintf(tf, " | cut %d", cut_ran ? 1 : 0);
	      if (cut_ran) fprintf(tf, " best %.4f rounds %d iters %d cpu %.2f status %s", cr_trace.best_lb,
	                           cr_trace.rounds, cr_trace.iterations, cr_trace.cpu, dnn_status_name(cr_trace.status));
	      if (cut_ran && cut_cp) fprintf(tf, " cp %d active %d stalled %d gaveup %d", cr_trace.cp_form, cr_trace.active, cr_trace.stalled, cr_trace.gaveup);
	      fprintf(tf, " | cutoff %.4f fathomed %d pool_out %zu", inc - DELTA, dnn_fathomed ? 1 : 0, dnn_pool_out.size());
	      if (dnn_trace_hist && cut_ran && !cr_trace.hist.empty()) {
	        // the phase's running best at each check, for replaying stop rules offline
	        fprintf(tf, " | hist");
	        for (const auto &h : cr_trace.hist) fprintf(tf, " %d:%.4f", h.first, h.second);
	      }
	      fprintf(tf, "\n");
	      fclose(tf);
	    }
	  }
	  if (save && !dnn_fathomed && save->m == m && dnn_warm) dnn_keep = save;
	  else delete save;
	}
      }
#endif
      node.set_warm(NULL);    // done with the parent's X and DNN state
    
      // ************** fathom / branch **************

      kids = 0;
      char fate;   // for the node trace

      /*
      */
      if (node.bound <= s->getObjective() - DELTA && !dnn_fathomed) {
	
	// kids = the number of child nodes formed,
	// kid[0]..kid[kids-1] hold the child nodes.
	
	qpbp->inc = s->getObjective();
	qpbp->cutoff_slack = 0;   // the children's bounds are scores here, not fathom tests
	qpbp->maxier = param->maxier_br;
	qpbp->maxier_nofathom = param->maxier_br;
	qpbp->step = param->param_step;
	qpbp->save_best = true;
	qpbp->improve   = false;
	qpbp->nofathom_patience = 0;   // only node bounds use patience
	set_branch_parameters(bp, param, use_J, reorder);
#ifdef HAVE_DNN
	// DNN strong branching (sb.*) chooses the line in place of the level's rule where it applies
	std::map<std::pair<int, int>, SBChild> sb_line;   // sb.reuse: the chosen line's children as bounded there
	SBStates sb_states;                               // sb.reuse = 2: and their states
	bool sb_chose = false;
	if (sb_max_depth >= 0 && dnn_keep)
	  sb_chose = dnn_strong_branch(q, node, n, m, U, bound + qpbp->lapU, s->getObjective(),
				       std::isnan(cut_lb) ? dnn_lb : cut_lb, *(DNNWarm *)dnn_keep, sb_xbar, dnn_pool_out, bp, stats,
				       &sb_line, &sb_states);
	const bool sb_row = bp->choose_row;
	const int sb_index = bp->fixed_index_in_assign;
#endif
	// every bound but GLB leaves its Frank-Wolfe point in X; the
	// children start from it (copied first: branch() may use X)
	WarmStart *warm = (param->which_bound != GLB_BND)
	  ? new_warm_start(node.p, n, X) : NULL;
#ifdef HAVE_DNN
	if (warm && dnn_keep) {
	  warm->dnn = dnn_keep;
	  warm->dnn_free = free_dnn_warm;
	  dnn_keep = NULL;
	}
	// the DNN extension below the last DNN depth: k levels from a miss at
	// that depth, one fewer per level below it
	if (warm && dnn_ran && !dnn_fathomed)
	  warm->dnn_ext = node.depth < dnn_max_depth ? 0
	    : (node.depth == dnn_max_depth ? dnn_ext : dnn_ext_in - 1);
	if (warm && !dnn_pool_out.empty()) warm->dnn_pool.swap(dnn_pool_out);
	// sb.reuse = 2: the children of the line strong branching chose take their states there
	if (warm && sb_chose && !sb_states.empty() && bp->choose_row == sb_row && bp->fixed_index_in_assign == sb_index) {
	  SBStates *own = new SBStates;
	  own->swap(sb_states);
	  warm->sb_own = own;
	  warm->sb_own_free = free_sb_states;
	}
#endif
#ifdef HAVE_DNN
	branch_set_dnn_marginals(dnn_xbar.empty() ? NULL : dnn_xbar.data(), m);
#endif
	branch(q, node, X, U, kid, kids, bound + qpbp->lapU,
	       qpbp, bp, loc_in_row, loc_kept);
	fate = 'B';
#ifdef HAVE_DNN
	branch_set_dnn_marginals(NULL, 0);
	if (sb_chose && !sb_line.empty()) {
	  // sb.reuse: strong branching bounded these children already. One it fathomed (a certified bound
	  // at the cutoff, which the incumbent can only lower) is not created, and counts with the children
	  // eliminated at branching; the others start from the bound they reached there, a certified lower
	  // bound like the one they inherit. Only on the line strong branching chose, as branch() took it.
	  bool row;
	  int line;
	  branch_last_line(row, line);
	  if (row == sb_row && line == sb_index) {
	    int w = 0;
	    for (i = 0; i < kids; i++) {
	      const int r = row ? line : (int)kid[i].pinv[line], c = row ? (int)kid[i].p[line] : line;
	      std::map<std::pair<int, int>, SBChild>::const_iterator it = sb_line.find(std::make_pair(r, c));
	      if (it != sb_line.end() && it->second.fathomed) continue;
	      if (it != sb_line.end() && it->second.lb > kid[i].bound) kid[i].bound = it->second.lb;
	      if (w != i) kid[w] = kid[i];
	      w++;
	    }
	    loc_kept -= kids - w;
	    kids = w;
	  }
	}
#endif
	for (i = 0; i < kids; i++)
	  kid[i].set_warm(warm);
	warm_start_release(warm);

	if (params->log_file && (bp->how == BRANCH_LOOKAHEAD || bp->how == BRANCH_LOOKAHEAD_ECC ||
				 bp->how == BRANCH_SIZE_LOOKAHEAD || bp->how == BRANCH_SIZE_XBAR_LOOKAHEAD)) {
	  log_matrix(params, "B|_", U);
	}
	
	if (dive) {
	  stats->l_level[node.depth] += qs_int(factor*(loc_in_row));
	  stats->e_level[node.depth] += 
	    qs_int(factor*(loc_in_row - loc_kept));
	  
	  if(kids > 0) {
	    // Sampling probability of each child. Default: the QPB score of its
	    // predicted bound. QAP_EST_XBAR=a: when the node has DNN marginals
	    // (rules 8 and 9), child (i,j) gets (1-mix) x_ij^a / sum + mix/kids
	    // (QAP_EST_XBAR_MIX, default 0.1; the uniform part keeps every
	    // child's probability positive, so the estimate stays unbiased).
	    static const double est_xbar_pow =
	      setting_d("est.xbar");
	    static const double est_xbar_mix =
	      setting_d("est.xbar_mix");
	    std::vector<double> prob(kids, 0.0);
	    bool by_xbar = false;
	    // QAP_EST_CHILD_QPB=1: score each child by its own QPB bound, not by
	    // its predicted bound (the parent's bound plus U_ij, which underrates
	    // how far apart siblings are): (1-mix) g^q / sum + mix/kids, mix =
	    // est.xbar_mix, so every child keeps a positive probability and the
	    // estimate stays unbiased. Only the probabilities change: the children
	    // are searched as they are (their predicted bounds untouched), and the
	    // clock of these bounds is the estimator's, not the tree's.
	    static const long est_child_qpb = setting_i("QAP_EST_CHILD_QPB");
#ifdef HAVE_DNN
	    if (est_xbar_pow > 0.0 && (int)dnn_xbar.size() == m * m) {
	      // local index of a free row/column = its rank among the free ones
	      std::vector<int> lrow(n, -1), lcol(n, -1);
	      for (int r = 0, k = 0; r < n; r++) if (node.p[r] <= NONE) lrow[r] = k++;
	      for (int c = 0, k = 0; c < n; c++) if (node.pinv[c] <= NONE) lcol[c] = k++;
	      double wsum = 0.0;
	      for (int k = 0; k < kids; k++) {
		double x = 0.0;
		for (int r = 0; r < n; r++)   // the pair this child fixes
		  if (node.p[r] <= NONE && kid[k].p[r] > NONE) {
		    x = dnn_xbar[lrow[r] * m + lcol[kid[k].p[r]]];
		    break;
		  }
		prob[k] = pow(std::max(x, 0.0), est_xbar_pow);
		wsum += prob[k];
	      }
	      if (wsum > 0.0) {
		by_xbar = true;
		for (int k = 0; k < kids; k++)
		  prob[k] = (1.0 - est_xbar_mix) * prob[k] / wsum + est_xbar_mix / kids;
	      }
	    }
#endif
	    if (!by_xbar && est_child_qpb && kids > 1) {
	      const double c0 = clock();
	      double wsum = 0.0;
	      for (int k = 0; k < kids; k++) {
		const double b = node_qpb_bound(q, kid[k], param);
		// a bound at or above the incumbent: the mix share alone (the gap
		// is negative there, and an even q would make it a large score)
		prob[k] = b < s->getObjective() ? score(s->getObjective(), stats->root_bound, b, params->score_exponent) : 0.0;
		if (!(prob[k] > 0.0)) prob[k] = 0.0;
		wsum += prob[k];
	      }
	      for (int k = 0; k < kids; k++)
		prob[k] = wsum > 0.0 ? (1.0 - est_xbar_mix) * prob[k] / wsum + est_xbar_mix / kids : 1.0 / kids;
	      by_xbar = true;   // the probabilities are set
	      const double dc = clock() - c0;
	      stats->start_time += dc;
	      stats->ier_start_time += dc;
	    }
	    if (!by_xbar) {
	      for(sum_of_scores=0.0,i=0;i<kids;i++) {
		prob[i] = score(s->getObjective(),stats->root_bound,
				kid[i].predicted_bound,
				params->score_exponent);
		sum_of_scores += prob[i];
	      }
	      for(i=0;i<kids;i++) prob[i] /= sum_of_scores;
	    }
	    val = drand();

	    sum_so_far = 0.0; i=0;
	    do {
	      sum_so_far += prob[i];
	      if(sum_so_far >= val) break;
	      i++;
	    } while(i<kids-1);

	    importance = prob[i];

	    push(stack,kid[i],stats);
	  }
	}
	else {
	  stats->l_level[node.depth] += loc_in_row;
	  stats->e_level[node.depth] += loc_in_row - loc_kept;
	  
	  for(i=0;i<kids;i++) {
	    push(stack,kid[i],stats);
	  }
	}
	for (i = 0; i < kids; i++)
	  kid[i].set_warm(NULL);    // the stack holds the references now
      }
      else {
	fate = dnn_fate ? dnn_fate : 'Q';
	if(dive)
	  stats->anotherFathom(node.depth,factor);
	else
	  stats->anotherFathom(node.depth);
      }
      if (trace) {
	bool row;
	int line;
	branch_last_line(row, line);
	node_trace(trace, node, fate, bound, dnn_lb, cut_lb, s->getObjective() - DELTA,
		   stats->ier_start_time, strat, row, line, kids);
      }
#ifdef HAVE_DNN
      if (dnn_keep) free_dnn_warm(dnn_keep);   // not handed to children
#endif
      
      if (dive) {
	stats->stopIteration(node.depth,strat,qpbp->fw_iter,factor);
	/*
	  std::cout << "factor: " << factor 
	  << "\tnew_factor: " << factor/importance
	  << "\tkids: " << kids
	  << "\timp: " << importance
	  << std::endl;
	*/
	
	factor = factor / importance;
      }
      else {
	stats->stopIteration(node.depth,strat,qpbp->fw_iter);
      }
    }

  // *************** shutdown *************************
  /*
  printf("init up fw lap dir [%.4f %.4f %.4f %.4f %.4f]\n",
	 s_init.elapsed(),s_update.elapsed(),
	 s_fw.elapsed()-(s_lap.elapsed()+s_dir.elapsed()),
	 s_lap.elapsed(),s_dir.elapsed());
  */

  if (dive) {
    params->est_factor = factor;
  }

  list_clean_up(stack, s->getObjective(), stats);

  if (stack == NULL) {
    stack = too_deep;
    stats->stack_size = list_length(stack);
  }

  M_FREE(X);  M_FREE(U);
  delete [] p;
  delete qr;
  delete qpbp;
  delete bp;

  stats->stop();  
}

void benchmark(QAP *q,Node *&stack,QAPSolution *s,
	       QAPStatistics *stats,
	       int max_CPU, int max_computed_bounds,
	       BNBParameters *params,int nlevel,int max_depth,
	       bool dive,int max_returned_depth)
{
  int benchmark_fixed = 7;

  for(int i=0;i<benchmark_fixed;i++) {
    stack->data.fix(i,i);
  }  
 
  s->setObjective(1e10);
  
  bnb(q,stack,s,stats,max_CPU,max_computed_bounds,params,nlevel,
      benchmark_fixed +2,false,50);

  stats->print();
  
}


/*
============================================================
 remove all nodes whose bound is >= val.
============================================================
 */
void list_clean_up(Node *&todo, double val, QAPStatistics *stats)
{
  if (todo == NULL) {
    return;
  }
  
  while ((todo != NULL) && (todo->data.bound >= val)) {
    list_head_remove(todo);
    stats->stack_size--;
  }

  if ((todo == NULL) || (todo->link == NULL)) {
    return;
  }
  
  Node *pred = todo;
  while (pred->link != NULL) {
    if(pred->link->data.bound >= val) {
      list_remove(pred);
      stats->stack_size--;
    }
    else {
      pred = pred->link;
    }
  }
}

/*
============================================================
  stack_setup(stack,id,n);

  Initializes the stack.  Normally, we initialize the stack
  to a single problem, in which all possible assignments
  are permitted.

============================================================
 */
void stack_setup(Node *&stack,QAPStatistics *stats,int &id,int n)
{
  QAPAssignment a(n);

  list_head_insert(stack,a);
  stats->stack_size = 1;
}

/*
============================================================
Below are some functions that can be used to test various
parts of the system.  These functions are not used in the
branch and bound algorithm.
============================================================

 */


// called by find_suboptimal()
void pop_alt(Node *&stack,QAPAssignment &a)
{
  if(stack!=NULL)
    {
      a = stack->data;
      list_head_remove(stack);
    }
}
void find_suboptimal(QAP *q,Node *&stack,QAPSolution *sln)
{
  int *p, m, n = sln->n;
  int kids, loc_in_row, loc_kept;
  QAPAssignment node;//, kid[n];
  double obj, bound;
  QPBParameters *qpbp;
  MAT *X, *U;
  QAP *qr;

  //  QAPAssignment **kid = new (QAPAssignment *)[n];
  QAPAssignment kid[n];

  qpbp = new QPBParameters;
  qpbp->compute_lapU = false;  qpbp->lapU = 0.0; qpbp->feasible = true;
  BranchParameters *bp = new BranchParameters();
  
  X = m_get(n,n);
  U = m_get(n,n);
  p = new int[n];
  qr = new QAP(n);

  qpbp->inc = sln->getObjective();
  
  qpbp->maxier = 200;
  qpbp->maxier_nofathom = 200;
  qpbp->step = 30;

  sln->obj = 1e10;

  while(1) {

  pop_alt(stack,node);

  if(node.n - node.nfix == 3) {
    solveSize3QAP(q,node,obj,p); 
    sln->update(obj,p);
    break;   // (was return, which skipped the clean-up below)
  }

  reduceQAP(q,qr,node);
  m  = qr->A->m;
  
  X = m_resize(X,m,m);
  U = m_resize(U,m,m);
  init_X(X,m);

  qpbp->shift = qr->shift;

  bound = qpbnd_parametric(qr->A,qr->B,qr->C,X,U,qpbp);
  std::cout << "Level " << node.depth << ", bound = " << bound << std::endl;
  
  qpbp->inc = sln->getObjective();
  qpbp->maxier = 200;
  qpbp->maxier_nofathom = 100;
  qpbp->step = 30;
  bp->use_best = n;
  bp->how = 3;
  bp->use_J = false;
  bp->reorder_children = true;
  bp->which_bound = QP_BND_PARAM;
  branch(q,node,X,U,kid,kids,bound,qpbp,bp,loc_in_row,loc_kept);

  list_head_insert(stack,kid[0]); 

  }

  M_FREE(X);
  M_FREE(U);
  delete [] p;
  delete qr;
  delete qpbp;
  delete bp;
}

/*
============================================================
  pop(stack,node,stats);

  Remove the first item in the stack and store it in the
  given QAPAssignment.
============================================================
 */
void pop(Node *&stack,QAPAssignment &a, QAPStatistics *stats)
{
  if(stack!=NULL)
    {
      a = stack->data;
      list_head_remove(stack);
      stats->stack_size--;
    }
  else
    stats->stack_size=0;
}

/*
============================================================
  push(stack,node,stats);

============================================================
 */
void push(Node *&stack,const QAPAssignment &node, QAPStatistics *stats)
{
  list_head_insert(stack,node);
  stats->stack_size++;
}
