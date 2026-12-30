/* fat.h: areas for discs that are only known up to a box of parameters ("fat discs").
   A fat disc stands for every disc B(z, r) with |z - (x, y)| <= e and rlo <= r <= rhi  (x, y, e, rlo, rhi machine numbers).
   Every such disc contains  in(F)  = B((x, y), rlo - e)   (empty if rlo <= e)
   and lies in               out(F) = B((x, y), rhi + e).
   Areas grow with the sets, so for all discs X, A_1 .. A_n of the fat discs FX, FA_1 .. FA_n:
       |X minus (A_1 u .. u A_n)| >= |in(FX) minus (out(FA_1) u .. u out(FA_n))|       (fminus, lower end)
       |X minus (A_1 u .. u A_n)| <= |out(FX) minus (in(FA_1) u .. u in(FA_n))|        (fminus, upper end)
       |in(FA_1) u .. u in(FA_n)| <= |A_1 u .. u A_n| <= |out(FA_1) u .. u out(FA_n)|   (funion)
   The areas of the fixed discs are enclosures from discs.h (boundary arcs, directed rounding):
       |X minus U| = |X u U| - |U|   with the two unions from union_fast  (n + 1 <= DMAX = 6 discs).
   If iv_fail is set by a call, the result must not be used (the callers below then give the trivial bounds). */
#ifndef FAT_H
#define FAT_H
#include "discs.h"
typedef struct { double x, y, rlo, rhi, e; } Fat;
static inline Disc fat_in(const Fat* F){ Disc d={F->x,F->y,dn_add(F->rlo,-F->e)}; if(!(d.r>0)) d.r=0; return d; }
static inline Disc fat_out(const Fat* F){ Disc d={F->x,F->y,up_add(F->rhi,F->e)}; if(!(d.r>0)) d.r=0; return d; }
/* enclosure of |X minus (A_1 u .. u A_n)| for fixed discs, n <= DMAX - 1 */
static I disc_minus(const Disc* X,const Disc* A,int n){ if(!(X->r>0)) return ip(0.0);
    I ax=disc_area(X->r); int f0=iv_fail; iv_fail=0;
    Disc T[DMAX]; int m=0; for(int i=0;i<n && m<DMAX-1;i++) if(A[i].r>0) T[m++]=A[i];
    if(m==0){ iv_fail=f0; return ax; }
    I u3=union_fast(T,m); T[m]=*X; I u4=union_fast(T,m+1); I v=isub(u4,u3);
    if(iv_fail){ v.lo=0; v.hi=ax.hi; iv_fail=f0; return v; }       /* trivial bounds; the caller's flag is kept */
    iv_fail=f0; if(v.lo<0) v.lo=0; if(v.hi>ax.hi) v.hi=ax.hi; if(v.hi<v.lo) v.hi=v.lo; return v; }
/* enclosure of |A_1 u .. u A_n| for fixed discs, n <= DMAX */
static I disc_union(const Disc* A,int n){ int f0=iv_fail; iv_fail=0; I u=union_fast(A,n);
    if(iv_fail){ double s=0; for(int i=0;i<n;i++) s=up_add(s,disc_area(A[i].r).hi); u.lo=0; u.hi=s; }
    iv_fail=f0; return u; }
/* bounds that hold for all discs of the fat discs */
static double fminus_lo(const Fat* X,const Fat* A,int n){ Disc x=fat_in(X), T[DMAX]; for(int i=0;i<n;i++) T[i]=fat_out(&A[i]); return disc_minus(&x,T,n).lo; }
static double fminus_hi(const Fat* X,const Fat* A,int n){ Disc x=fat_out(X), T[DMAX]; for(int i=0;i<n;i++) T[i]=fat_in(&A[i]); return disc_minus(&x,T,n).hi; }
static double funion_hi(const Fat* A,int n){ Disc T[DMAX]; for(int i=0;i<n;i++) T[i]=fat_out(&A[i]); return disc_union(T,n).hi; }
static double funion_lo(const Fat* A,int n){ Disc T[DMAX]; for(int i=0;i<n;i++) T[i]=fat_in(&A[i]); return disc_union(T,n).lo; }
#endif
