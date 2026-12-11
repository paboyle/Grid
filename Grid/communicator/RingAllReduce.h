/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/communicator/RingAllReduce.h

    Copyright (C) 2026

Author: Peter Boyle <pboyle@bnl.gov>

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See the full license in the file "LICENSE" in the top level distribution
    directory
*************************************************************************************/
/*  END LEGAL */
#pragma once

NAMESPACE_BEGIN(Grid);

/////////////////////////////////////////////////////////////////////////////
// Vector all-reduce on point-to-point only (SendToRecvFrom), no MPI
// collectives: reduce-scatter ring followed by all-gather ring.  A
// communicator-level primitive: needs only CartesianCommunicator.
//
//   RingAllReduce(comm, buf, n)           flat ring over all P ranks
//   CartesianRingAllReduce(comm, buf, n, orthogDim=-1)
//                                         ring along each processor dimension
//                                         in turn (P_d ranks per ring).
//                                         orthogDim in 0..Nd-1: that dimension is
//                                         SKIPPED, so the result is the sum over
//                                         all ranks sharing my coordinate in it
//                                         (e.g. orthogDim=3: sum over each
//                                         time-slice of processors separately).
//                                         -1: all dimensions (full allreduce).
//
// Why: Cray MPICH device-buffer MPI_Allreduce aborts above ~8 MB (MPI_FLOAT,
// measured 4.4 MB pass / 13.3 MB fail) and delivers 5.8 GB/s where P2P rings
// deliver ~17 GB/s.  A ring has no size cliff -- every step is one symmetric
// SendToRecvFrom of one chunk.
//
// Cost model, N bytes per rank:
//   flat      : 2(P-1) steps, 2N(P-1)/P bytes per rank -- bandwidth-optimal,
//               latency 2(P-1) x step  (P=288: 574 steps)
//   cartesian : sum_d 2(P_d-1) steps, ~2N per dimension -- few steps, each on
//               a neighbour link (3.6.4.4: 26 steps, ~8N bytes)
// Rule of thumb: cartesian for tens of MB, flat for hundreds of MB.
//
// Buffer memory space: whatever SendToRecvFrom accepts on this build (device
// under ACCELERATOR_AWARE_MPI); the reduction runs as accelerator_for on a
// deviceVector working copy, so the caller's buffer is only ever memcpy'd.
// Deterministic: summation order is fixed by rank and chunk index, so the
// result is bitwise reproducible run to run (MPI_Allreduce need not be),
// though it differs from MPI's order at rounding level.
//
// n elements of T; T must support + on the accelerator (RealF/RealD,
// ComplexF/ComplexD).  sizeof(T)*chunk must be a multiple of 4 bytes
// (SendToRecvFrom counts int32 words); true for all supported T.
/////////////////////////////////////////////////////////////////////////////

// Ring all-reduce among P ranks with given next/prev neighbours; `me` is this
// rank's position in the ring.  work has P*c elements, scratch has c.
template<class T>
void RingAllReduceCore(CartesianCommunicator *comm,
		       T *work, T *scratch, uint64_t c, int P, int me, int next, int prev)
{
  if ( P==1 ) return;
  uint64_t bytes = c*sizeof(T);
  // reduce-scatter: after P-1 steps rank me owns fully reduced chunk (me+1)%P
  for(int s=0;s<P-1;s++){
    int sendc = (me - s     + 2*P) % P;
    int recvc = (me - s - 1 + 2*P) % P;
    comm->SendToRecvFrom((void *)&work[sendc*c], next, (void *)scratch, prev, bytes);
    T *dst = &work[recvc*c];
    accelerator_for(i, c, 1, { dst[i] = dst[i] + scratch[i]; });
  }
  // all-gather: circulate the reduced chunks
  for(int s=0;s<P-1;s++){
    int sendc = (me - s + 1 + 2*P) % P;
    int recvc = (me - s     + 2*P) % P;
    comm->SendToRecvFrom((void *)&work[sendc*c], next, (void *)&work[recvc*c], prev, bytes);
  }
}

template<class T>
void RingAllReduce(CartesianCommunicator *comm, T *buf, uint64_t n)
{
  int P  = comm->ProcessorCount();
  int me = comm->ThisRank();
  if ( P==1 || n==0 ) return;
  uint64_t c = (n + P - 1)/P;
  deviceVector<T> work(c*P);
  deviceVector<T> scratch(c);
  T *w = &work[0];
  accelerator_for(i, c*P, 1, { w[i] = T(0.0); });
  acceleratorCopyDeviceToDevice((void *)buf, (void *)w, n*sizeof(T));
  RingAllReduceCore(comm, w, &scratch[0], c, P, me, (me+1)%P, (me+P-1)%P);
  acceleratorCopyDeviceToDevice((void *)w, (void *)buf, n*sizeof(T));
}

template<class T>
void CartesianRingAllReduce(CartesianCommunicator *comm, T *buf, uint64_t n, int orthogDim=-1)
{
  if ( comm->ProcessorCount()==1 || n==0 ) return;
  int Nd = comm->_ndimension;
  GRID_ASSERT( orthogDim >= -1 && orthogDim < Nd );
  for(int d=0;d<Nd;d++){
    if ( d==orthogDim ) continue;              // leave this dimension unsummed
    int P = comm->_processors[d];
    if ( P==1 ) continue;
    int me = comm->_processor_coor[d];
    int next, prev;
    comm->ShiftedRanks(d, 1, prev, next);   // (dim, shift, source, dest)
    uint64_t c = (n + P - 1)/P;
    deviceVector<T> work(c*P);
    deviceVector<T> scratch(c);
    T *w = &work[0];
    accelerator_for(i, c*P, 1, { w[i] = T(0.0); });
    acceleratorCopyDeviceToDevice((void *)buf, (void *)w, n*sizeof(T));
    RingAllReduceCore(comm, w, &scratch[0], c, P, me, next, prev);
    acceleratorCopyDeviceToDevice((void *)w, (void *)buf, n*sizeof(T));
  }
}

/////////////////////////////////////////////////////////////////////////////
// Cartesian ring ALLGATHER, point-to-point only.
//
//   CartesianRingAllGather(comm, buf, chunk)
//     buf holds P*chunk elements of T.  Block index = the Grid LEXICOGRAPHIC
//     index of the owning process coordinate (dimension 0 fastest,
//     Lexicographic::CoorFromIndex convention), NOT the MPI rank: on entry my
//     chunk is at buf[CartesianLexIndex(comm)*chunk]; on exit block L is the
//     chunk of the process at coordinate CoorFromIndex(L).  Map to ranks with
//     comm->RankFromProcessorCoor.  (Ranks and coordinates are NOT related
//     lexicographically on Frontier -- the OptimalCommunicator relabels ranks
//     for shared-memory locality; assuming rank order gave a wrong inverse,
//     VERIFY 0.9965, 2026-08-26.)
//
// Dimension by dimension from dimension 0 (fastest) upward: each stage is a
// ring over the P_d ranks of that line, after which the held block is the
// concatenation over that coordinate in the lexicographic nesting.  Bytes
// sent per rank ~N = P*chunk in total (dominated by the last stage): 8x less
// than a zero-padded CartesianRingAllReduce.  Steps: sum_d (P_d-1).  Exact.
//
// Written for the dense coarse-coarse apply (every rank owns rows of A^{-1}
// and needs the whole x): 1.86 ms with the allreduce ring at 288 ranks was
// wire speed but moved 35 MB per rank to deliver 4.4.
/////////////////////////////////////////////////////////////////////////////
inline int CartesianLexIndex(CartesianCommunicator *comm)
{
  int idx=0, stride=1;
  for(int d=0; d<(int)comm->_ndimension; d++){ idx += comm->_processor_coor[d]*stride; stride *= comm->_processors[d]; }
  return idx;
}

//
//   CartesianRingAllGather(comm, buf, chunk, dim)   dim in 0..Nd-1: gather along
//     ONE processor dimension only.  buf holds P_dim*chunk elements; on entry my
//     chunk is at buf[coor[dim]*chunk], on exit block c is the chunk of the rank
//     at coordinate c along dim with all other coordinates equal to mine.  Every
//     rank of the line holds the same result (e.g. dim=3 after a
//     CartesianRingAllReduce(orthogDim=3): the boss of each spatial line can then
//     write the P_t-times-longer vector, not the P-times-longer one).
/////////////////////////////////////////////////////////////////////////////
//
//   CartesianRingAllGather(comm, buf, chunk, work, dim=-1)   the same, with the
//     ping-pong buffer supplied by the caller: work holds at least P*chunk
//     elements (P as for buf) in the memory space of buf.  A caller that
//     gathers again and again (the dense coarse-coarse apply, every coarsest-
//     level solve of a multigrid) keeps one: made per call it would be a
//     device allocation and free each time, and new memory to the MPI library,
//     which must register it (or open its IPC handle) before the first send.
/////////////////////////////////////////////////////////////////////////////
template<class T>
void CartesianRingAllGather(CartesianCommunicator *comm, T *buf, uint64_t chunk, T *work, int dim=-1)
{
  int P  = comm->ProcessorCount();
  int Nd = comm->_ndimension;
  GRID_ASSERT( dim >= -1 && dim < Nd );
  if ( dim >= 0 ) P = comm->_processors[dim];      // ranks in my line along dim
  if ( P==1 || chunk==0 ) return;
  int mylex = (dim<0) ? CartesianLexIndex(comm) : comm->_processor_coor[dim];
  // ping-pong between buf and work; the held block lives at offset `off` in `cur`
  T *cur = buf;       uint64_t off = (uint64_t)mylex*chunk;
  T *oth = work;
  uint64_t blk = chunk;                        // elements in the held block
  for(int d=0; d<Nd; d++){                     // dimension 0 first: it is the fastest lex index
    if ( dim>=0 && d!=dim ) continue;          // single-dimension gather
    int Pd = comm->_processors[d];
    if ( Pd==1 ) continue;
    int med = comm->_processor_coor[d];
    int next, prev;
    comm->ShiftedRanks(d, 1, prev, next);      // (dim, shift, source, dest)
    GRID_ASSERT( (blk*sizeof(T))%4 == 0 );
    acceleratorCopyDeviceToDevice((void *)(cur+off), (void *)(oth+(uint64_t)med*blk), blk*sizeof(T));
    for(int t=1;t<Pd;t++){
      int sendslot = (med - t + 1 + Pd) % Pd;
      int recvslot = (med - t     + Pd) % Pd;
      comm->SendToRecvFrom((void *)(oth+(uint64_t)sendslot*blk), next,
                           (void *)(oth+(uint64_t)recvslot*blk), prev, blk*sizeof(T));
    }
    T *tmp = cur; cur = oth; oth = tmp; off = 0;
    blk *= Pd;
  }
  GRID_ASSERT( blk == (uint64_t)P*chunk );
  if ( cur != buf ) acceleratorCopyDeviceToDevice((void *)cur, (void *)buf, blk*sizeof(T));
}
// The ping-pong buffer allocated here, for the occasional caller.
template<class T>
void CartesianRingAllGather(CartesianCommunicator *comm, T *buf, uint64_t chunk, int dim=-1)
{
  int P  = comm->ProcessorCount();
  GRID_ASSERT( dim >= -1 && dim < (int)comm->_ndimension );
  if ( dim >= 0 ) P = comm->_processors[dim];
  if ( P==1 || chunk==0 ) return;
  deviceVector<T> work((uint64_t)P*chunk);
  CartesianRingAllGather(comm, buf, chunk, &work[0], dim);
}

/////////////////////////////////////////////////////////////////////////////
// Cartesian ALL-TO-ALL along one processor dimension, point-to-point only.
//
//   CartesianRingAllToAll(comm, sbuf, rbuf, chunk, dim)
//     sbuf, rbuf each hold P_dim*chunk elements of T.  Block index is the
//     process COORDINATE along dim (not the MPI rank -- ShiftedRanks resolves
//     the OptimalCommunicator relabelling): sbuf[c*chunk] is my data destined
//     for the rank at coordinate c along dim; on exit rbuf[c*chunk] is the
//     block that rank sent me.  All other coordinates equal mine.
//
// Direct-pairwise, NOT ring-forwarding: P_dim-1 symmetric exchanges, step k
// with the +/-k neighbours (ShiftedRanks == MPI_Cart_shift, arbitrary shift),
// each moving one chunk with no store-and-forward.  Per-rank traffic
// (P_dim-1)*chunk -- a factor P below the AllGather's replicated P*chunk, which
// is the point for the pencil-FFT transpose (partition the orthogonal coords
// rather than replicate the whole transform line on every rank).
//
// On a switched fabric a distance-k send is one logical hop, so direct-pairwise
// moves the minimum; ring-forwarding would only win on a true physical ring.
// Every step is one SendToRecvFrom of one chunk: no collective, no size cliff.
// Send/recv-rank binding follows Cshift_mpi.h: ShiftedRanks(dim,k,xmit,recv)
// sends to coord-k, receives from coord+k.  Steps: P_dim-1.  Exact.
/////////////////////////////////////////////////////////////////////////////
template<class T>
void CartesianRingAllToAll(CartesianCommunicator *comm,
                           T *sbuf, T *rbuf, uint64_t chunk, int dim)
{
  int Nd = comm->_ndimension;
  GRID_ASSERT( dim >= 0 && dim < Nd );
  int P  = comm->_processors[dim];
  int me = comm->_processor_coor[dim];
  if ( chunk==0 ) return;
  GRID_ASSERT( (chunk*sizeof(T))%4 == 0 );      // SendToRecvFrom counts int32 words
  uint64_t bytes = chunk*sizeof(T);

  // my own block never goes on the wire
  acceleratorCopyDeviceToDevice((void *)&sbuf[(uint64_t)me*chunk],
                                (void *)&rbuf[(uint64_t)me*chunk], bytes);
  if ( P==1 ) return;

  for(int k=1;k<P;k++){
    int xmit_to_rank, recv_from_rank;
    comm->ShiftedRanks(dim, k, xmit_to_rank, recv_from_rank); // xmit=coord-k, recv=coord+k
    uint64_t sidx = (uint64_t)((me - k + P) % P);   // block destined for the coord-k rank
    uint64_t ridx = (uint64_t)((me + k) % P);       // block arriving from the coord+k rank
    comm->SendToRecvFrom((void *)&sbuf[sidx*chunk], xmit_to_rank,
                         (void *)&rbuf[ridx*chunk], recv_from_rank, bytes);
  }
}

NAMESPACE_END(Grid);
