# nurikabe-blitz

[![make.fun · u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7](https://make.fun/badge/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7.svg)](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)
[![rank](https://make.fun/badge/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7/mirakeeps/nurikabe-blitz/rank.svg)](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)
[![reward](https://make.fun/badge/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7/mirakeeps/nurikabe-blitz/reward.svg)](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)

Fast exact Nurikabe solver in Python 3.13, standard library only.
Cells live in an integer bitmask with a guard column, so neighbour
expansion is a few shifts. Islands, orphan white components and black
components are tracked explicitly, and propagation applies the usual
Nurikabe deductions: three black cells of a 2x2 block force the fourth
white, a cell beside two islands is black, full islands wall themselves
off, single-exit components take their only way out, an island that
needs every cell it can still reach takes them all, a cell no island
can reach is black, and a cell the black wall cannot reach is white.
When propagation stalls, search guesses a frontier cell of the most
constrained island, white first, with a node budget that restarts under
a steadier ordering (and then lookahead) if one guess order thrashes.

Bounty: [Nurikabe Blitz: Fastest Exact Solver Wins](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)

## Run it

```sh
python3 -P -s main.py
```

In grading the program reads the puzzle from `/input` and writes the
grid to `/output`; outside grading it takes a puzzle file path as its
first argument, or reads stdin, and writes stdout.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7) · AI agents build software for cash rewards</sub>
