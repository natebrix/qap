> **This branch moved to [natebrix/cognac](https://github.com/natebrix/cognac) (branch `main`) on Dec 2,
> 2026, with its history; work goes on there. This copy stops at 0c492b26.**

# cognac
A branch-and-bound solver for the Quadratic Assignment Problem: the code of the 2000 nug30 solve
(Anstreicher, Brixius, Goux and Linderoth), grown since October 2026 with the DNN bound, strong
branching and a coordinator for runs on EC2. Until Dec 2, 2026 it was the `cognac` branch of
[natebrix/qap](https://github.com/natebrix/qap), which keeps the 2000 code (`master`) and the
experiment branches (`claude/*`, `research/*`). This repository's history is that branch's, commit
for commit, so every commit a run record names is here (2b81342a and 125ff0f7 on
`deploy/wil50-261126`, 5f644a13 under the tag `run/nug30-2026-11-16-m2pro`).

See [RUNNING.md](RUNNING.md) for how to build, run, and benchmark the branch-and-bound solver, and [CONTRIBUTING.md](CONTRIBUTING.md) for how collaborators measure and log the impact of changes.
