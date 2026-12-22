// Approximate minimum degree (AMD) ordering.
//
// Translated from AMD as vendored in OSQP v1.0.0
// (algebra/_common/lin_sys/qdldl/amd/src: amd_order, amd_valid,
// amd_preprocess, amd_aat, amd_1, amd_2, amd_postorder, amd_post_tree).
//
// AMD, Copyright (c) 1996-2015, Timothy A. Davis, Patrick R. Amestoy, and
// Iain S. Duff. All Rights Reserved. Distributed under the BSD 3-Clause
// license; the full text is in THIRD_PARTY_LICENSES/AMD-BSD-3-Clause.txt.
//
// Modified: the single workspace array of amd_1 is split into named arrays,
// the statistics in Info and the debugging code are omitted (they do not
// affect the ordering), and errors are reported with a MoonBit error type.
// Every statement that influences the ordering is kept in the original order
// so that the permutation is identical to SuiteSparse AMD.

///|
/// `EMPTY` in AMD: "no node".
let empty : Int32 = -1

///|
/// `FLIP(i) = -i - 2` marks a node index as deleted or absorbed (it is its own
/// inverse).
fn flip(i : Int32) -> Int32 {
  -i - 2
}

///|
/// Problems with the input pattern.
#derive(Debug, Eq)
pub(all) suberror AmdError {
  /// Column pointers are not monotone, or a row index is out of range.
  InvalidMatrix(String)
}

///|
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for AmdError with fn output(self, logger) {
  match self {
    InvalidMatrix(message) => logger.write_string(message)
  }
}

///|
/// Checks a CSC sparsity pattern (`AMD_valid`).
///
/// Parameters:
/// - `n_row`, `n_col`: matrix dimensions.
/// - `ap`: column pointers (at least `n_col + 1` entries for nonnegative dimensions).
/// - `ai`: row indices (at least `ap[n_col]` entries when pointers are valid).
///
/// Buffer lengths are unchecked. Returns `0` (`AMD_OK`) for a sorted,
/// duplicate-free pattern, `1` (`AMD_OK_BUT_JUMBLED`) for unsorted or
/// repeated row indices within a column, or `-2` (`AMD_INVALID`) for
/// negative dimensions, invalid pointers, or out-of-range row indices.
///
/// Example:
/// ```mbt check
/// test {
///   inspect(@amd.valid(2, 2, [0, 1, 2], [0, 1]), content="0")
///   inspect(@amd.valid(2, 2, [0, 2, 2], [1, 0]), content="1")
///   inspect(@amd.valid(-1, 2, [0, 0, 0], []), content="-2")
/// }
/// ```
pub fn valid(
  n_row : Int32,
  n_col : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
) -> Int32 {
  if n_row < 0 || n_col < 0 {
    return -2
  }
  let nz = ap[n_col]
  if ap[0] != 0 || nz < 0 {
    return -2
  }
  let mut result = 0
  for j in 0..<n_col {
    let p1 = ap[j]
    let p2 = ap[j + 1]
    if p1 > p2 {
      return -2
    }
    let mut ilast = empty
    for p in p1..<p2 {
      let i = ai[p]
      if i < 0 || i >= n_row {
        return -2
      }
      if i <= ilast {
        result = 1
      }
      ilast = i
    }
  }
  result
}

///|
/// Sorts and de-duplicates a jumbled pattern by transposing it into
/// `(rp, ri)` (`AMD_preprocess`). `w` and `flag` are `n`-length work arrays.
fn preprocess(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  rp : FixedArray[Int32],
  ri : FixedArray[Int32],
  w : FixedArray[Int32],
  flag : FixedArray[Int32],
) -> Unit {
  for i in 0..<n {
    w[i] = 0
    flag[i] = empty
  }
  for j in 0..<n {
    for p in ap[j]..<ap[j + 1] {
      let i = ai[p]
      if flag[i] != j {
        w[i] = w[i] + 1
        flag[i] = j
      }
    }
  }
  rp[0] = 0
  for i in 0..<n {
    rp[i + 1] = rp[i] + w[i]
  }
  for i in 0..<n {
    w[i] = rp[i]
    flag[i] = empty
  }
  for j in 0..<n {
    for p in ap[j]..<ap[j + 1] {
      let i = ai[p]
      if flag[i] != j {
        ri[w[i]] = j
        w[i] = w[i] + 1
        flag[i] = j
      }
    }
  }
}

///|
/// Column counts of `A + A'` without the diagonal (`AMD_aat`); returns their
/// sum. `tp` is an `n`-length work array.
fn aat(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  len : FixedArray[Int32],
  tp : FixedArray[Int32],
) -> Int32 {
  for k in 0..<n {
    len[k] = 0
  }
  for k in 0..<n {
    let p1 = ap[k]
    let p2 = ap[k + 1]
    let mut p = p1
    while p < p2 {
      let j = ai[p]
      if j < k {
        len[j] = len[j] + 1
        len[k] = len[k] + 1
        p = p + 1
      } else if j == k {
        p = p + 1
        break
      } else {
        break
      }
      let pj2 = ap[j + 1]
      let mut pj = tp[j]
      while pj < pj2 {
        let i = ai[pj]
        if i < k {
          len[i] = len[i] + 1
          len[j] = len[j] + 1
          pj = pj + 1
        } else if i == k {
          pj = pj + 1
          break
        } else {
          break
        }
      }
      tp[j] = pj
    }
    tp[k] = p
  }
  for j in 0..<n {
    for pj in tp[j]..<ap[j + 1] {
      let i = ai[pj]
      len[i] = len[i] + 1
      len[j] = len[j] + 1
    }
  }
  let mut nzaat = 0
  for k in 0..<n {
    nzaat = nzaat + len[k]
  }
  nzaat
}

///|
/// Resets the `W` marker array when the flag would overflow (`clear_flag`).
fn clear_flag(
  wflg : Int32,
  wbig : Int32,
  w : FixedArray[Int32],
  n : Int32,
) -> Int32 {
  if wflg < 2 || wflg >= wbig {
    for x in 0..<n {
      if w[x] != 0 {
        w[x] = 1
      }
    }
    return 2
  }
  wflg
}

///|
/// Builds the quotient graph of `A + A'` and runs the minimum degree
/// elimination (`AMD_1`). On return `last` holds the permutation and `next`
/// its inverse.
fn amd_1(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  last : FixedArray[Int32],
  next : FixedArray[Int32],
  len : FixedArray[Int32],
  iwlen : Int32,
  alpha : Double,
  aggressive : Bool,
) -> Unit {
  let pe = FixedArray::make(n, 0)
  let nv = FixedArray::make(n, 0)
  let head = FixedArray::make(n, 0)
  let elen = FixedArray::make(n, 0)
  let degree = FixedArray::make(n, 0)
  let w = FixedArray::make(n, 0)
  let iw = FixedArray::make(iwlen, 0)
  // As in C, Sp aliases Nv and Tp aliases W until AMD_2 reinitialises them.
  let sp = nv
  let tp = w
  let mut pfree = 0
  for j in 0..<n {
    pe[j] = pfree
    sp[j] = pfree
    pfree = pfree + len[j]
  }
  for k in 0..<n {
    let p1 = ap[k]
    let p2 = ap[k + 1]
    let mut p = p1
    while p < p2 {
      let j = ai[p]
      if j < k {
        iw[sp[j]] = k
        sp[j] = sp[j] + 1
        iw[sp[k]] = j
        sp[k] = sp[k] + 1
        p = p + 1
      } else if j == k {
        p = p + 1
        break
      } else {
        break
      }
      let pj2 = ap[j + 1]
      let mut pj = tp[j]
      while pj < pj2 {
        let i = ai[pj]
        if i < k {
          iw[sp[i]] = j
          sp[i] = sp[i] + 1
          iw[sp[j]] = i
          sp[j] = sp[j] + 1
          pj = pj + 1
        } else if i == k {
          pj = pj + 1
          break
        } else {
          break
        }
      }
      tp[j] = pj
    }
    tp[k] = p
  }
  for j in 0..<n {
    for pj in tp[j]..<ap[j + 1] {
      let i = ai[pj]
      iw[sp[i]] = j
      sp[i] = sp[i] + 1
      iw[sp[j]] = i
      sp[j] = sp[j] + 1
    }
  }
  amd_2(
    n, pe, iw, len, iwlen, pfree, nv, next, last, head, elen, degree, w, alpha, aggressive,
  )
}

///|
/// The approximate minimum degree algorithm with aggressive absorption,
/// mass elimination and indistinguishable-node detection (`AMD_2`).
fn amd_2(
  n : Int32,
  pe : FixedArray[Int32],
  iw : FixedArray[Int32],
  len : FixedArray[Int32],
  iwlen : Int32,
  pfree_in : Int32,
  nv : FixedArray[Int32],
  next : FixedArray[Int32],
  last : FixedArray[Int32],
  head : FixedArray[Int32],
  elen : FixedArray[Int32],
  degree : FixedArray[Int32],
  w : FixedArray[Int32],
  alpha : Double,
  aggressive : Bool,
) -> Unit {
  let mut pfree = pfree_in
  let mut me = empty
  let mut mindeg = 0
  let mut nel = 0
  let mut lemax = 0
  let mut dense = if alpha < 0.0 {
    n - 2
  } else {
    (alpha * n.to_double().sqrt()).to_int()
  }
  dense = if 16 > dense { 16 } else { dense }
  dense = if n < dense { n } else { dense }
  for i in 0..<n {
    last[i] = empty
    head[i] = empty
    next[i] = empty
    nv[i] = 1
    w[i] = 1
    elen[i] = 0
    degree[i] = len[i]
  }
  let wbig = 2147483647 - n
  let mut wflg = clear_flag(0, wbig, w, n)
  // initialise degree lists and eliminate dense and empty rows
  for i in 0..<n {
    let deg = degree[i]
    if deg == 0 {
      elen[i] = flip(1)
      nel = nel + 1
      pe[i] = empty
      w[i] = 0
    } else if deg > dense {
      nv[i] = 0
      elen[i] = empty
      nel = nel + 1
      pe[i] = empty
    } else {
      let inext = head[deg]
      if inext != empty {
        last[inext] = i
      }
      next[i] = inext
      head[deg] = i
    }
  }
  while nel < n {
    // get the pivot of minimum degree
    let mut deg = mindeg
    while deg < n {
      me = head[deg]
      if me != empty {
        break
      }
      deg = deg + 1
    }
    mindeg = deg
    let inext0 = next[me]
    if inext0 != empty {
      last[inext0] = empty
    }
    head[deg] = inext0
    let elenme = elen[me]
    let mut nvpiv = nv[me]
    nel = nel + nvpiv
    nv[me] = -nvpiv
    let mut degme = 0
    let mut pme1 = 0
    let mut pme2 = 0
    if elenme == 0 {
      // construct the new element in place
      pme1 = pe[me]
      pme2 = pme1 - 1
      for p in pme1..<(pme1 + len[me]) {
        let i = iw[p]
        let nvi = nv[i]
        if nvi > 0 {
          degme = degme + nvi
          nv[i] = -nvi
          pme2 = pme2 + 1
          iw[pme2] = i
          let ilast = last[i]
          let inext = next[i]
          if inext != empty {
            last[inext] = ilast
          }
          if ilast != empty {
            next[ilast] = inext
          } else {
            head[degree[i]] = inext
          }
        }
      }
    } else {
      // construct the new element in empty space at the end of iw
      let mut p = pe[me]
      pme1 = pfree
      let slenme = len[me] - elenme
      let mut knt1 = 1
      while knt1 <= elenme + 1 {
        let mut e = me
        let mut pj = p
        let mut ln = slenme
        if knt1 <= elenme {
          e = iw[p]
          p = p + 1
          pj = pe[e]
          ln = len[e]
        }
        let mut knt2 = 1
        while knt2 <= ln {
          let i = iw[pj]
          pj = pj + 1
          let nvi = nv[i]
          if nvi > 0 {
            if pfree >= iwlen {
              // compress iw (garbage collection)
              pe[me] = p
              len[me] = len[me] - knt1
              if len[me] == 0 {
                pe[me] = empty
              }
              pe[e] = pj
              len[e] = ln - knt2
              if len[e] == 0 {
                pe[e] = empty
              }
              for j in 0..<n {
                let pn = pe[j]
                if pn >= 0 {
                  pe[j] = iw[pn]
                  iw[pn] = flip(j)
                }
              }
              let mut psrc = 0
              let mut pdst = 0
              let pend = pme1 - 1
              while psrc <= pend {
                let j = flip(iw[psrc])
                psrc = psrc + 1
                if j >= 0 {
                  iw[pdst] = pe[j]
                  pe[j] = pdst
                  pdst = pdst + 1
                  let lenj = len[j]
                  for knt3 = 0; knt3 <= lenj - 2; knt3 = knt3 + 1 {
                    iw[pdst] = iw[psrc]
                    pdst = pdst + 1
                    psrc = psrc + 1
                  }
                }
              }
              let p1 = pdst
              for q in pme1..<pfree {
                iw[pdst] = iw[q]
                pdst = pdst + 1
              }
              pme1 = p1
              pfree = pdst
              pj = pe[e]
              p = pe[me]
            }
            degme = degme + nvi
            nv[i] = -nvi
            iw[pfree] = i
            pfree = pfree + 1
            let ilast = last[i]
            let inext = next[i]
            if inext != empty {
              last[inext] = ilast
            }
            if ilast != empty {
              next[ilast] = inext
            } else {
              head[degree[i]] = inext
            }
          }
          knt2 = knt2 + 1
        }
        if e != me {
          // absorb element e into the new element
          pe[e] = flip(me)
          w[e] = 0
        }
        knt1 = knt1 + 1
      }
      pme2 = pfree - 1
    }
    degree[me] = degme
    pe[me] = pme1
    len[me] = pme2 - pme1 + 1
    elen[me] = flip(nvpiv + degme)
    // compute |Le \ Lme| for all elements
    wflg = clear_flag(wflg, wbig, w, n)
    for pme in pme1..<=pme2 {
      let i = iw[pme]
      let eln = elen[i]
      if eln > 0 {
        let nvi = -nv[i]
        let wnvi = wflg - nvi
        for p in pe[i]..<(pe[i] + eln) {
          let e = iw[p]
          let mut we = w[e]
          if we >= wflg {
            we = we - nvi
          } else if we != 0 {
            we = degree[e] + wnvi
          }
          w[e] = we
        }
      }
    }
    // degree update and element absorption
    for pme in pme1..<=pme2 {
      let i = iw[pme]
      let p1 = pe[i]
      let p2 = p1 + elen[i] - 1
      let mut pn = p1
      let mut hash : UInt32 = 0
      let mut deg_i = 0
      if aggressive {
        for p in p1..<=p2 {
          let e = iw[p]
          let we = w[e]
          if we != 0 {
            let dext = we - wflg
            if dext > 0 {
              deg_i = deg_i + dext
              iw[pn] = e
              pn = pn + 1
              hash = hash + e.reinterpret_as_uint()
            } else {
              // aggressive absorption: e is not adjacent to me
              pe[e] = flip(me)
              w[e] = 0
            }
          }
        }
      } else {
        for p in p1..<=p2 {
          let e = iw[p]
          let we = w[e]
          if we != 0 {
            let dext = we - wflg
            deg_i = deg_i + dext
            iw[pn] = e
            pn = pn + 1
            hash = hash + e.reinterpret_as_uint()
          }
        }
      }
      elen[i] = pn - p1 + 1
      let p3 = pn
      let p4 = p1 + len[i]
      for p in (p2 + 1)..<p4 {
        let j = iw[p]
        let nvj = nv[j]
        if nvj > 0 {
          deg_i = deg_i + nvj
          iw[pn] = j
          pn = pn + 1
          hash = hash + j.reinterpret_as_uint()
        }
      }
      if elen[i] == 1 && p3 == pn {
        // mass elimination
        pe[i] = flip(me)
        let nvi = -nv[i]
        degme = degme - nvi
        nvpiv = nvpiv + nvi
        nel = nel + nvi
        nv[i] = 0
        elen[i] = empty
      } else {
        degree[i] = if degree[i] < deg_i { degree[i] } else { deg_i }
        iw[pn] = iw[p3]
        iw[p3] = iw[p1]
        iw[p1] = me
        len[i] = pn - p1 + 1
        hash = hash % n.reinterpret_as_uint()
        let h = hash.reinterpret_as_int()
        let j = head[h]
        if j <= empty {
          next[i] = flip(j)
          head[h] = flip(i)
        } else {
          next[i] = last[j]
          last[j] = i
        }
        last[i] = h
      }
    }
    degree[me] = degme
    lemax = if lemax > degme { lemax } else { degme }
    wflg = wflg + lemax
    wflg = clear_flag(wflg, wbig, w, n)
    // supervariable detection
    for pme in pme1..<=pme2 {
      let mut i = iw[pme]
      if nv[i] < 0 {
        let h = last[i]
        let j0 = head[h]
        if j0 == empty {
          i = empty
        } else if j0 < empty {
          i = flip(j0)
          head[h] = empty
        } else {
          i = last[j0]
          last[j0] = empty
        }
        while i != empty && next[i] != empty {
          let ln = len[i]
          let eln = elen[i]
          for p in (pe[i] + 1)..<(pe[i] + ln) {
            w[iw[p]] = wflg
          }
          let mut jlast = i
          let mut j = next[i]
          while j != empty {
            let mut ok = len[j] == ln && elen[j] == eln
            let mut p = pe[j] + 1
            while ok && p <= pe[j] + ln - 1 {
              if w[iw[p]] != wflg {
                ok = false
              }
              p = p + 1
            }
            if ok {
              // j is indistinguishable from i: absorb it
              pe[j] = flip(i)
              nv[i] = nv[i] + nv[j]
              nv[j] = 0
              elen[j] = empty
              j = next[j]
              next[jlast] = j
            } else {
              jlast = j
              j = next[j]
            }
          }
          wflg = wflg + 1
          i = next[i]
        }
      }
    }
    // restore degree lists and remove nonprincipal supervariables
    let mut p = pme1
    let nleft = n - nel
    for pme in pme1..<=pme2 {
      let i = iw[pme]
      let nvi = -nv[i]
      if nvi > 0 {
        nv[i] = nvi
        let mut d = degree[i] + degme - nvi
        d = if d < nleft - nvi { d } else { nleft - nvi }
        let inext = head[d]
        if inext != empty {
          last[inext] = i
        }
        next[i] = inext
        last[i] = empty
        head[d] = i
        mindeg = if mindeg < d { mindeg } else { d }
        degree[i] = d
        iw[p] = i
        p = p + 1
      }
    }
    nv[me] = nvpiv
    len[me] = p - pme1
    if len[me] == 0 {
      pe[me] = empty
      w[me] = 0
    }
    if elenme != 0 {
      pfree = p
    }
  }
  // postordering
  for i in 0..<n {
    pe[i] = flip(pe[i])
  }
  for i in 0..<n {
    elen[i] = flip(elen[i])
  }
  for i in 0..<n {
    if nv[i] == 0 {
      let mut j = pe[i]
      if j == empty {
        continue
      }
      while nv[j] == 0 {
        j = pe[j]
      }
      let e = j
      j = i
      while nv[j] == 0 {
        let jnext = pe[j]
        pe[j] = e
        j = jnext
      }
    }
  }
  postorder(n, pe, nv, elen, w, head, next, last)
  for k in 0..<n {
    head[k] = empty
    next[k] = empty
  }
  for e in 0..<n {
    let k = w[e]
    if k != empty {
      head[k] = e
    }
  }
  nel = 0
  for k in 0..<n {
    let e = head[k]
    if e == empty {
      break
    }
    next[e] = nel
    nel = nel + nv[e]
  }
  for i in 0..<n {
    if nv[i] == 0 {
      let e = pe[i]
      if e != empty {
        next[i] = next[e]
        next[e] = next[e] + 1
      } else {
        next[i] = nel
        nel = nel + 1
      }
    }
  }
  for i in 0..<n {
    let k = next[i]
    last[k] = i
  }
}

///|
/// Postorders the assembly tree, visiting the largest child of each node
/// last (`AMD_postorder`).
fn postorder(
  nn : Int32,
  parent : FixedArray[Int32],
  nv : FixedArray[Int32],
  fsize : FixedArray[Int32],
  order : FixedArray[Int32],
  child : FixedArray[Int32],
  sibling : FixedArray[Int32],
  stack : FixedArray[Int32],
) -> Unit {
  for j in 0..<nn {
    child[j] = empty
    sibling[j] = empty
  }
  for j = nn - 1; j >= 0; j = j - 1 {
    if nv[j] > 0 {
      let par = parent[j]
      if par != empty {
        sibling[j] = child[par]
        child[par] = j
      }
    }
  }
  for i in 0..<nn {
    if nv[i] > 0 && child[i] != empty {
      let mut fprev = empty
      let mut maxfrsize = empty
      let mut bigfprev = empty
      let mut bigf = empty
      let mut f = child[i]
      while f != empty {
        let frsize = fsize[f]
        if frsize >= maxfrsize {
          maxfrsize = frsize
          bigfprev = fprev
          bigf = f
        }
        fprev = f
        f = sibling[f]
      }
      let fnext = sibling[bigf]
      if fnext != empty {
        if bigfprev == empty {
          child[i] = fnext
        } else {
          sibling[bigfprev] = fnext
        }
        sibling[bigf] = empty
        sibling[fprev] = bigf
      }
    }
  }
  for i in 0..<nn {
    order[i] = empty
  }
  let mut k = 0
  for i in 0..<nn {
    if parent[i] == empty && nv[i] > 0 {
      k = post_tree(i, k, child, sibling, order, stack)
    }
  }
}

///|
/// Non-recursive depth-first postorder of one tree (`AMD_post_tree`).
fn post_tree(
  root : Int32,
  k_in : Int32,
  child : FixedArray[Int32],
  sibling : FixedArray[Int32],
  order : FixedArray[Int32],
  stack : FixedArray[Int32],
) -> Int32 {
  let mut k = k_in
  let mut head = 0
  stack[0] = root
  while head >= 0 {
    let i = stack[head]
    if child[i] != empty {
      let mut f = child[i]
      while f != empty {
        head = head + 1
        f = sibling[f]
      }
      let mut h = head
      f = child[i]
      while f != empty {
        stack[h] = f
        h = h - 1
        f = sibling[f]
      }
      child[i] = empty
    } else {
      head = head - 1
      order[i] = k
      k = k + 1
    }
  }
  k
}

///|
/// Computes a fill-reducing ordering of the symmetric pattern `A + A'`
/// (`AMD_order`).
///
/// Parameters:
/// - `n`: dimension of the square `n x n` pattern (`n >= 0`).
/// - `ap`, `ai`: CSC column pointers (length `>= n + 1`) and row indices
///   (length `>= ap[n]`); supplying only the upper triangle is sufficient.
/// - `dense`: dense-row threshold control (default `10.0`, as used by OSQP).
/// - `aggressive`: whether to perform aggressive absorption (default `true`).
///
/// Returns `perm` with `perm[k]` giving the original index of the `k`-th pivot.
///
/// Errors:
/// - `AmdError::InvalidMatrix` if `n < 0`, buffer lengths are too short, or
///   the pattern fails `valid`.
///
/// Example:
/// ```mbt check
/// test {
///   let perm = @amd.order(3, [0, 1, 2, 3], [0, 1, 2])
///   inspect(perm.length(), content="3")
/// }
/// ```
pub fn order(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  dense~ : Double = 10.0,
  aggressive~ : Bool = true,
) -> FixedArray[Int32] raise AmdError {
  if n < 0 || ap.length() < n + 1 {
    raise InvalidMatrix("need n >= 0 and n + 1 column pointers")
  }
  if n == 0 {
    return []
  }
  let nz = ap[n]
  if nz < 0 || ai.length() < nz {
    raise InvalidMatrix("row index array shorter than p[n] = \{nz}")
  }
  let status = valid(n, n, ap, ai)
  if status == -2 {
    raise InvalidMatrix("column pointers or row indices out of range")
  }
  let len = FixedArray::make(n, 0)
  let pinv = FixedArray::make(n, 0)
  let perm = FixedArray::make(n, 0)
  let (cp, ci) = if status == 1 {
    let rp = FixedArray::make(n + 1, 0)
    let ri = FixedArray::make(if nz > 1 { nz } else { 1 }, 0)
    preprocess(n, ap, ai, rp, ri, len, pinv)
    (rp, ri)
  } else {
    (ap, ai)
  }
  let nzaat = aat(n, cp, ci, len, perm)
  let iwlen = nzaat + nzaat / 5 + n
  amd_1(n, cp, ci, perm, pinv, len, iwlen, dense, aggressive)
  perm
}
