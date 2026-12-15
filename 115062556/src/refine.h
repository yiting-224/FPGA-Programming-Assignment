// Initial placement, legality repair and move-based refinement.
#pragma once

#include <vector>

#include "state.h"
#include "util.h"

// Places all nodes of S.H from scratch (S must be initialised with all -1):
// nodes are visited in BFS order and each goes to the FPGA with the lowest
// added link cost that still has room.
void greedyPlace(PartState& S, Rng& rng);

// Moves nodes until no capacity or I/O limit is exceeded (best effort).
// Returns true if the state ends up without overflow.
bool repairOverflow(PartState& S, Rng& rng, const Deadline& dl);

// Greedy k-way refinement: repeatedly moves single nodes to the FPGA that
// lowers the total link cost most, keeping the solution legal. Only nodes
// next to a moved node are revisited. Returns the number of moves made.
long long refineGreedy(PartState& S, Rng& rng, const Deadline& dl);

// Simulated annealing over single-node moves (legal moves only). Each step
// picks a random node and proposes its best legal target; uphill moves are
// accepted with probability exp(-delta / temperature). The best state seen is
// restored at the end. `sweeps` = number of proposals per node; `tempScale`
// scales the automatically chosen start temperature. With keepBest = false
// the last legal state is kept instead (a perturbation for iterated search).
// If `focus` is given, only those nodes are moved (sweeps count per focus node).
// With softIO, I/O limits are penalised like capacity instead of being hard
// (slower; meant for small focus sets). With maxSeconds > 0 the schedule is
// shortened (fewer proposals per temperature) if the first stage shows that
// the full schedule would take longer than that.
void anneal(PartState& S, Rng& rng, const Deadline& dl, double sweeps, double tempScale,
            bool keepBest = true, const std::vector<int>* focus = nullptr, bool softIO = false,
            double maxSeconds = 0.0);

// Nodes on hyperedges that use a missing link (the source and the sinks on
// unlinked FPGAs), then their neighbours, at most maxNodes in total. Empty if
// no missing link is used.
std::vector<int> linkViolationNodes(const Hypergraph& H, const Topology& T, const std::vector<int>& part,
                                    int maxNodes);

// Topology-aware relabeling: exchanges the whole contents of two FPGAs (one
// may be empty) when capacities and I/O limits allow it and the total link
// cost drops. Repeats until no exchange helps. Returns true if S changed.
// With annealPerm (and missing links in the topology) the block permutation
// is first annealed, which is needed to untangle e.g. ring topologies.
bool relabelBlocks(PartState& S, Rng& rng, const Deadline& dl, bool annealPerm = true);
