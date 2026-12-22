///|
/// ================================================================
/// 編碼系統（第四代）：統一編碼層
/// ---------------------------------------------------------------
/// 編碼拓撲（三保留 + 三新增）：
///   [保留] 主序乘積（col = x·|Y| + y；kproduct/marginal/mutual_info）
///   [保留] 緊密 rank 打包（遮罩 m 之上緊密表，索引 = rank_of(key,m)；
///          mask_size(m) = 2^{|m|}；cond_mi/collect_marg/restrict/glue2/
///          ci_glue/certify_inconsistent/ipfp/keep_marg 皆用此）
///   [保留] 函式層點世界（sheaf/ 之截面 = 長 n 向量、開集 = 遮罩）
///   [新增] 雙生序列節點序（twinseq：二部孿生圖之 2n 位元序列節點排序，
///          事實副本在前、反事實副本在後；causal.twin_joint 對應）
///   [新增] CSR 競技場（Arena：一次性配置的稀疏/稠密共享池，
///          切片視圖零拷貝；Kernel 由其 mk_view 切出）
///   [新增] 通用多維步長（Strided：任意維度 dims + strides 視圖，
///          支援任意軸置換/切片/重讀，零拷貝）
/// 已廢除：全域位元遮罩（洞位恒 0 的 2^{maxbit+1} 編碼）——
///   原 mask_size(m)=2^{最高位+1} 與「洞位恒 0」語意已全面替換為緊密 rank 打包；
///   presheaf/blanket/causal/sheaf 之所有邊緣表皆為 2^{|m|} 緊密表。
///
/// 標籤式零拷貝（EncodingTag）：Kernel/視圖可攜帶編碼標籤，
/// 任意編碼間轉換（product ↔ rank ↔ strided）皆以「換視圖不改資料」完成，
/// 僅在必要時（非結構同構）才做顯式重排。
/// 定理：
///   T-enc-1 緊密 rank 打包：rank_of ∘ expand_key = id 且 expand_key ∘ rank_of = id（遮罩內）
///   T-enc-2 多維步長：任意維度視圖 at 計算正確、切片/置換組合封閉
///   T-enc-3 CSR 競技場：arena 切片視圖零拷貝（physical_equal）、與獨立建構同值
///   T-enc-4 編碼標籤：同標籤零轉換；異標籤轉換保語意（往返恆等）
///   T-enc-5 雙生序列節點序：孿生位元序（事實 0..n−1、反事實 n..2n−1）與
///           twin_joint 之 col 編碼一致（可執行見證）

///|
/// 編碼標籤常數（EncodingTag）： Kernel 之附加標籤（0 = 未標記）。
/// 1 = 主序乘積（product）、2 = 緊密 rank 打包（rank）、3 = 多維步長（strided）、
/// 4 = 雙生序列節點序（twinseq）、5 = CSR 競技場（arena）。
pub const TAG_NONE : Int32 = 0

///|
pub const TAG_PROD : Int32 = 1

///|
pub const TAG_RANK : Int32 = 2

///|
pub const TAG_STRIDED : Int32 = 3

///|
pub const TAG_TWIN : Int32 = 4

///|
pub const TAG_ARENA : Int32 = 5

///|
/// 編碼標籤名稱。
pub fn tag_name(t : Int32) -> String {
  if t == TAG_NONE {
    "none"
  } else if t == TAG_PROD {
    "product"
  } else if t == TAG_RANK {
    "rank"
  } else if t == TAG_STRIDED {
    "strided"
  } else if t == TAG_TWIN {
    "twinseq"
  } else if t == TAG_ARENA {
    "arena"
  } else {
    "unknown"
  }
}

///|
/// ===== 通用多維步長（Strided N-D view；零拷貝） =====
/// dims[d] ≥ 1、strides[d] ≥ 1；元素 (i_0,…,i_{k−1}) 位於
/// buf[off + Σ i_d·strides[d]]；dims/strides 長度相等（維度 ≤ 8）。
pub(all) struct Strided {
  buf : Array[Double]
  off : Int32
  dims : Array[Int32]
  strides : Array[Int32]
  tag : Int32
}

///|
/// 檢驗 dims/strides 合法（正維度、正步長、範圍）。
pub fn strided_ok(s : Strided) -> Bool {
  let k = s.dims.length()
  if k < 1 || k > 8 || s.strides.length() != k || s.off < 0 {
    return false
  }
  let mut span = s.off
  for d in 0..<k {
    if s.dims[d] < 1 || s.strides[d] < 1 {
      return false
    }
    span = span + (s.dims[d] - 1) * s.strides[d]
  }
  span < s.buf.length()
}

///|
/// 由 Kernel 建 2-D 步長視圖（零拷貝；rs/cs 直接成為 strides）。
pub fn strided_of_kernel(k : Kernel) -> Strided {
  Strided::{
    buf: k.buf,
    off: k.off,
    dims: [k.rows, k.cols],
    strides: [k.rs, k.cs],
    tag: TAG_STRIDED,
  }
}

///|
/// 由陣列 + dims 建緊密步長視圖（row-major strides；零拷貝）。
pub fn strided_new(dims : Array[Int32], buf : Array[Double]) -> Strided {
  let k = dims.length()
  if k < 1 || k > 8 {
    abort("strided_new: dims must be 1..8")
  }
  let strides = Array::make(k, 1)
  let mut acc = 1
  let mut d = k - 1
  while d >= 0 {
    if dims[d] < 1 {
      abort("strided_new: non-positive dim")
    }
    strides[d] = acc
    acc = acc * dims[d]
    d = d - 1
  }
  if acc != buf.length() {
    abort("strided_new: buffer length mismatch")
  }
  Strided::{ buf, off: 0, dims, strides, tag: TAG_STRIDED, }
}

///|
/// 多維索引 → 緩衝索引（row-major 混合基底）。
pub fn strided_index(s : Strided, idx : Array[Int32]) -> Int32 {
  let k = s.dims.length()
  if idx.length() != k {
    abort("strided_index: rank mismatch")
  }
  let mut p = s.off
  for d in 0..<k {
    if idx[d] < 0 || idx[d] >= s.dims[d] {
      abort("strided_index: out of range")
    }
    p = p + idx[d] * s.strides[d]
  }
  p
}

///|
/// 多維讀取。
pub fn strided_at(s : Strided, idx : Array[Int32]) -> Double {
  s.buf[strided_index(s, idx)]
}

///|
/// 多維寫入（別名語意：寫入即見於底層）。
pub fn strided_set(s : Strided, idx : Array[Int32], x : Double) -> Unit {
  s.buf[strided_index(s, idx)] = x
}

///|
/// 軸切片：固定軸 d 於位置 i（回傳降一維視圖；零拷貝）。
pub fn strided_slice(s : Strided, d : Int32, i : Int32) -> Strided {
  let k = s.dims.length()
  if d < 0 || d >= k || i < 0 || i >= s.dims[d] {
    abort("strided_slice: bad axis/position")
  }
  let nd = Array::make(0, 0)
  let ns = Array::make(0, 0)
  nd.clear()
  ns.clear()
  for x in 0..<k {
    if x != d {
      nd.push(s.dims[x])
      ns.push(s.strides[x])
    }
  }
  Strided::{
    buf: s.buf,
    off: s.off + i * s.strides[d],
    dims: nd,
    strides: ns,
    tag: s.tag,
  }
}

///|
/// 軸置換：perm 為新軸序（perm[new] = old；零拷貝，只重排 dims/strides）。
pub fn strided_permute(s : Strided, perm : Array[Int32]) -> Strided {
  let k = s.dims.length()
  if perm.length() != k {
    abort("strided_permute: perm rank mismatch")
  }
  let nd = Array::make(k, 1)
  let ns = Array::make(k, 1)
  let seen = Array::make(k, false)
  for d in 0..<k {
    let o = perm[d]
    if o < 0 || o >= k || seen[o] {
      abort("strided_permute: invalid permutation")
    }
    seen[o] = true
    nd[d] = s.dims[o]
    ns[d] = s.strides[o]
  }
  Strided::{ buf: s.buf, off: s.off, dims: nd, strides: ns, tag: s.tag, }
}

///|
/// 2-D 步長視圖 → Kernel（零拷貝；dims/strides 即 rows/cols/rs/cs）。
pub fn strided_to_kernel(s : Strided) -> Kernel {
  if s.dims.length() != 2 {
    abort("strided_to_kernel: need rank-2 view")
  }
  Kernel::{
    rows: s.dims[0],
    cols: s.dims[1],
    buf: s.buf,
    off: s.off,
    rs: s.strides[0],
    cs: s.strides[1],
    tag: s.tag,
  }
}

///|
/// 步長視圖轉置（2-D；零拷貝：交換 dims 與 strides——轉置即換視圖）。
pub fn strided_transpose(s : Strided) -> Strided {
  if s.dims.length() != 2 {
    abort("strided_transpose: need rank-2 view")
  }
  Strided::{
    buf: s.buf,
    off: s.off,
    dims: [s.dims[1], s.dims[0]],
    strides: [s.strides[1], s.strides[0]],
    tag: s.tag,
  }
}

///|
/// ===== CSR 競技場（Arena）：一次配置、零拷貝切片 =====
/// 池 = 單一 Array[Double] + 游標 top；alloc 切出連續區段回傳視圖。
pub(all) struct Arena {
  pool : Array[Double]
  mut top : Int32
}

///|
/// 新建競技場（容量 capacity 元素）。
pub fn arena_new(capacity : Int32) -> Arena {
  if capacity < 1 {
    abort("arena_new: capacity must be >= 1")
  }
  Arena::{ pool: Array::make(capacity, 0.0), top: 0, }
}

///|
/// 配置 rows×cols 視圖：於池中切連續區段（零額外分配）；越界即中止。
pub fn arena_alloc(arena : Arena, rows : Int32, cols : Int32) -> Kernel {
  if rows < 1 || cols < 1 {
    abort("arena_alloc: empty shape")
  }
  let n = rows * cols
  if arena.top + n > arena.pool.length() {
    abort("arena_alloc: arena exhausted")
  }
  let k = Kernel::{
    rows,
    cols,
    buf: arena.pool,
    off: arena.top,
    rs: cols,
    cs: 1,
    tag: TAG_ARENA,
  }
  arena.top = arena.top + n
  k
}

///|
/// 歸零配置（回傳視圖，內容清零）。
pub fn arena_zero(arena : Arena, rows : Int32, cols : Int32) -> Kernel {
  let k = arena_alloc(arena, rows, cols)
  for i in 0..<(rows * cols) {
    k.buf[k.off + i] = 0.0
  }
  k
}

///|
/// 競技場重置（游標歸零；資料不擦，交由呼叫端覆蓋）。
pub fn arena_reset(arena : Arena) -> Unit {
  arena.top = 0
}

///|
/// 競技場已用元素數。
pub fn arena_used(arena : Arena) -> Int32 {
  arena.top
}

///|
/// ===== 雙生序列節點序（TwinSeq） =====
/// n 節點孿生圖之 2n 位元節點序：index v = 事實副本 (v < n)、
/// index n+v = 反事實副本。twinseq_col(x_fact, x_cf) 組出 twin_joint 之 col。
pub(all) struct TwinSeq {
  n : Int32
}

///|
/// 建孿生序（n 節點）。
pub fn towerseq_new(n : Int32) -> TwinSeq {
  if n < 1 || n > 15 {
    abort("twinseq_new: n must be 1..15")
  }
  TwinSeq::{ n, }
}

///|
/// 事實/反事實位元向量 → 孿生序 col（事實副本低 n 位、反事實副本高 n 位）。
pub fn twinseq_col(ts : TwinSeq, x_fact : Int32, x_cf : Int32) -> Int32 {
  if x_fact < 0 || x_fact >= 1 << ts.n || x_cf < 0 || x_cf >= 1 << ts.n {
    abort("twinseq_col: out of range")
  }
  x_fact | (x_cf << ts.n)
}

///|
/// 拆解孿生序 col → (x_fact, x_cf)。
pub fn twinseq_split(ts : TwinSeq, col : Int32) -> (Int32, Int32) {
  let mask = (1 << ts.n) - 1
  (col & mask, col >> ts.n)
}

///|
/// 孿生序之節點標籤（index → "F_v" | "C_v"）。
pub fn twinseq_label(ts : TwinSeq, index : Int32) -> String {
  if index < 0 || index >= 2 * ts.n {
    abort("twinseq_label: index out of range")
  }
  if index < ts.n {
    "F_\{index}"
  } else {
    "C_\{index - ts.n}"
  }
}

///|
/// ===== 帶編碼標籤的零拷貝視圖（編碼欄位） =====
/// 檢驗 kernel 符合指定編碼標籤（layout 條件 + 數值結構）。
pub fn kernel_has_tag(k : Kernel, tag : Int32) -> Bool {
  if tag == TAG_PROD || tag == TAG_ARENA {
    // 主序乘積 / 競技場：列主序連續
    k.cs == 1 && k.rs == k.cols
  } else if tag == TAG_RANK {
    // 緊密 rank：表大小必為 2 的冪
    let n = k.rows * k.cols
    n > 0 && (n & (n - 1)) == 0
  } else if tag == TAG_STRIDED {
    // 步長視圖：任何合法 (off, rs, cs) 皆可（含轉置 rs < cols）；末元素須在緩衝內
    k.off >= 0 &&
    k.rs >= 1 &&
    k.cs >= 1 &&
    k.off + (k.rows - 1) * k.rs + (k.cols - 1) * k.cs < k.buf.length()
  } else if tag == TAG_TWIN {
    // 雙生序：cols = 2^{2n}（偶次冪）
    let c = k.cols
    c >= 4 && (c & (c - 1)) == 0 && c.popcnt() == 1 && ctz(c) % 2 == 0
  } else {
    true
  }
}

///|
/// 整數尾零計數（2-進位指數；c > 0）。
pub fn ctz(x : Int32) -> Int32 {
  let mut c = 0
  let mut v = x
  while v > 1 && (v & 1) == 0 {
    v = v >> 1
    c = c + 1
  }
  c
}

///|
/// 零拷貝編碼重讀：把 kernel 視為其他標籤（不搬資料、只換詮釋）。
/// 若為可逆的結構同構（product↔strided、rank 佈局）回傳同 buf 視圖；
/// 否則 abort（呼叫端須先確認語意相容）。
pub fn recode_zero_copy(
  k : Kernel,
  rows : Int32,
  cols : Int32,
  tag : Int32,
) -> Kernel {
  if rows < 1 || cols < 1 || rows * cols != k.rows * k.cols {
    abort("recode_zero_copy: element count mismatch")
  }
  if !is_contiguous(k) {
    abort("recode_zero_copy: layout must be contiguous")
  }
  Kernel::{ rows, cols, buf: k.buf, off: k.off, rs: cols, cs: 1, tag, }
}
