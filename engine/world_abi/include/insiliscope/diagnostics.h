/* SPDX-License-Identifier: BSD-3-Clause */
// The world model's diagnostics for a C++ host, outside the C ABI: timings of the last block walk, a world's memory by
// owner, and the thread count. Nothing here changes an output. (A host declared these by hand before 2026-12-08.)
#ifndef INSILISCOPE_DIAGNOSTICS_H
#define INSILISCOPE_DIAGNOSTICS_H

struct IscWorld;

namespace isc {

// This thread's last block walk as numbers: walk, cells, generate, prep, take, rows (seconds), blocks, prepped, forks,
// nCells, cellsBuilt (at most n). (engine/structure/world.h QueryTimes)
void QueryTimesOut(double* out, int n);

// A world's memory by owner, at most n numbers. (engine/structure/world.h World::MemoryOut)
void WorldMemoryOut(const IscWorld* w, double* out, int n);

// Threads the core's ParallelFor may use: 0 = the hardware's (capped at 16 or by ISC_THREADS), 1 = serial.
// (engine/base/WorldPool.h)
void SetWorldThreads(int n);

} // namespace isc

#endif
