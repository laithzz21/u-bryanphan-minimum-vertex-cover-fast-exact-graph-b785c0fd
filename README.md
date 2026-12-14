# u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/laithzz21/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/laithzz21/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

A stdlib-only Python program that computes the exact minimum vertex cover size for a batch of graphs (N ≤ 40). Input is `T`, then per graph `N M` followed by `M` edges `u v`; output is one exact minimum per line. It reads `/input/<id>.in` files to `/output/<id>.out` when present, otherwise stdin to stdout. Method: degree-0/1 kernelisation, connected-component splitting, then `tau(G) = |V| - alpha(G)` with the maximum independent set found as a maximum clique of the complement graph via bitmask branch-and-bound with a greedy-colouring upper bound.

## Run it

```sh
python3 main.py
```

---

<sub>Entered on make.fun ref=5kda0hwb</sub>
