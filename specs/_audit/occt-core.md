# occt-core 移植忠实度审查（2026-09-20）

> **文件/行号口径（2026-10-20）**：本报告的路径与物理行号是 2026-09-20 基线的记录。本报告引用的是 `occt-core` 自己的 `gcpnts.rs`（该文件仍在），与 T-192 拆成 `gcpnts/` 目录的 **`occt-geom`** 同名文件不是同一个模块；其余路径按当前树复核，需要子文件映射时见 `_index.md` §0 的表 A / 表 B。

> 范围：`crates/occt-core/src/**`（196 个 `.rs` / 33,919 行）。只读审查，未改任何源码。
> 方法：① 关键词扫描（`not ported|UNPORTED|PARKED|simplif|fallback|heuristic|sampled|empiric|for now|workaround` → **40 命中**；`Source:` → **198 命中**；`ponytail` → **7 命中**）；② 对 12 个候选逐条读上下文并回查 `D:\source\OCCT-src`；③ 抽样逐行对读 7 个"声称移植"的函数（见 §4）。

## 结论摘要

1. **自创 15 项**（其中 5 项在 live 几何/网格路径上，会静默改变数值结果）：`gcpnts.rs` 的 `UniformDeflection`/`TangentialDeflection`、`elib/intersect.rs::circle_plane_intersection`、`elib/surface_eval.rs::surface_d2`、`geom/polyline_simplify.rs`（RDP）、`elib/measure.rs`（整套自造积分/采样）。
2. **最高危**：`crates/occt-core/src/gcpnts.rs:87-137` —— 用"递归中点二分 + `MAX_DEPTH = 16` 截断"冒充 `GCPnts_UniformDeflection`，缺 OCCT 的 `Linear/Circular/Curved/Composite` 分派与末尾 `Controle` 修正；该函数经 `occt-topo/src/wireframe.rs:48`（`edge_to_polyline`）进入 `brepmesh`/`shape_mesh`/`geometry_query` 活路径。
3. **同一 crate 内已有忠实件**：`gcpnts_perform.rs`（`GCPnts_TangentialDeflection::PerformCurve` 逐行移植，`1.5/0.75*dusave` 已核对 `TangentialDeflection.cxx:836-857`）、`gcpnts_estim.rs`、`intana2d/`、`intres2d/`、`bspl/`、`math_*`。`gcpnts.rs` 与它们并存 ⇒ 属"该用忠实件却另造一套"。
4. **4 项"假出处"**（文件头写 `Source: Xxx/`，但 OCCT 的该包根本没有这些函数）：`convert/`、`cslib/mod.rs`、`gprop/mod.rs`、`bnd/{intersect,obb_pca}.rs`。这比实现差异更危险：会让后续审查误判为已对齐。**✅ 已全部改正（T-45，2026-09-20）**：7 处文件头改为"port-internal + 已核对的包内容"，见发现 11–15 的处置行。
5. **7 项已登记**（`io/obj.rs`、`io/stl.rs`、`io/ply.rs`、`kernel/osd.rs::sha1_hex`、`bvh/bvh_query/mesh_queries.rs` 全扫描回退、`geom/csg.rs`（消费侧登记）、`elib/clib.rs` 的两处例外返回）——见 §3，本身可接受但仍列出。
6. **未发现**规则明令禁止的"面积比/长度滤边/体积门"式自创；`bspl/`、`gp/`、`intana2d/`、`intres2d/`、`intf/`、`intcurve/`、`intimpargen/`、`math_*`、`gprop/gprops/`、`poly/{connect,merge_nodes,triangulation_full}` 抽样比对未发现自创。

## 发现

### 1. `UniformDeflection` 用二分+深度截断冒充 `GCPnts_UniformDeflection`（live 网格路径）
- 判定：**自创**
- 证据：`crates/occt-core/src/gcpnts.rs:30` `const MAX_DEPTH: usize = 16;`；`crates/occt-core/src/gcpnts.rs:124`
  `if dev > tol && depth < MAX_DEPTH && params.len() < max_pts { subdivide(...) }`
  `crates/occt-core/src/gcpnts.rs:122` `let dev = point_segment_dist(&pm, &pa, &pb);`（只看中点，不是真最大偏差）
- OCCT 对应：`GCPnts_UniformDeflection.cxx:311-352`（`initialize`：`GetDefType` 分派 + `Controle` 末尾点修正）、`:192-206`（Circular 解析点数）、`CPnts_UniformDeflection.cxx:190-249`（Curved 推进器）。**OCCT 没有深度截断**。
- 影响：**会改变结果**。直线/圆走 OCCT 的解析分支（直线上恰好 2 点）；此实现永远走二分，点数与参数分布都不同。live：`occt-topo/src/wireframe.rs:48` → `edge_to_polyline` → `brepmesh.rs`/`shape_mesh.rs`/`geometry_query.rs`；另 `occt-geom/src/curve_approx.rs:26`、`occt-geom/src/gcpnts.rs:288`（自创二分族已随 T-42 删除；现 `gcpnts/{abscissa,length,sampling}.rs` 为忠实件）。
- 建议：删掉 `subdivide`，改调 `GCPnts_UniformDeflection.cxx:311-352` 的四分支 + `Controle`（`:142-160`）；Curved 分支按 `CPnts_UniformDeflection.cxx` 移植。当前实现按 `:30` 标"未移植"。

- **处置（✅ 已完成：T-42，2026-09-20）**：自创的 `UniformDeflection` 二分族（含 `subdivide*`/`enforce_min_points`/`MAX_DEPTH`）整体删除；`gcpnts.rs:8-14` 模块头把 `GCPnts_UniformDeflection`/`QuasiUniformDeflection`/`UniformAbscissa` 登记为 **UNPORTED**（不伪造 OCCT 分支）；两个 live 消费者（`wireframe::edge_to_polyline`、`meshing/geom_tool::{discretize_curve,discretize_iso_curve}`）改走 `gcpnts_perform.rs:52` 的 `CurveTessellator`/`perform_tangential_curve`（= `GCPnts_TangentialDeflection.cxx:522-916`）。门禁逐项等于基线。

### 2. `QuasiUniformDeflection`/`TangentialDeflection` 同为二分近似，且与同 crate 忠实件冲突
- 判定：**自创**
- 证据：`crates/occt-core/src/gcpnts.rs:139-140` `/// count is always odd (matches `GCPnts_QuasiUniformDeflection`)`；`:149-150`
  `let base = UniformDeflection::from_curve(c, a, b, tol, max_pts); ... 插入中点`
  `crates/occt-core/src/gcpnts.rs:214` `if (dev > tol || dangle > angle_tol) && depth < MAX_DEPTH {`
- OCCT 对应：`GCPnts_QuasiUniformDeflection.cxx`（独立迭代器，非"二分+插中点"）；`GCPnts_TangentialDeflection.cxx:522-916`（已由 `gcpnts_perform.rs:52` 逐行移植）。
- 影响：会改变点数与参数。live：`occt-topo/src/meshing/geom_tool.rs:421,443`（`GeomTool::discretize_curve`/`discretize_iso_curve`）、`occt-geom/src/gcpnts.rs:298`（同上，已随 T-42 删除）。
- 建议：`from_curve_with_deriv` 改为委托 `perform_tangential_curve`（`gcpnts_perform.rs:52`，即 `TangentialDeflection.cxx:522-916`）；`QuasiUniformDeflection` 按 `GCPnts_QuasiUniformDeflection.cxx` 重写，否则标"未移植"。

- **处置（✅ 已完成：T-42）**：`from_curve_with_deriv` 已委托忠实 `perform_tangential_curve`；`QuasiUniformDeflection` 与 `UniformDeflection` 一并在 `gcpnts.rs:8` 标 **UNPORTED**（OCCT 侧对应 `GCPnts_QuasiUniformDeflection.cxx`/`GCPnts_UniformAbscissa.cxx`）。
- **后记（2026-12-05 复核：UNPORTED 已被完整移植取代）**：`crates/occt-geom/src/gcpnts/` 现为忠实件 ——
  `uniform_deflection.rs`（`Source: GCPnts_UniformDeflection.hxx/.cxx` + `CPnts_UniformDeflection.hxx/.cxx/.lxx`，
  `GetDefType` 四分支 Linear/Circular/Curved/Composite + `Controle` 末尾点修正）与
  `quasi_uniform_deflection.rs`（`Source: GCPnts_QuasiUniformDeflection.cxx:44-623`，`Adaptor3d_Curve` 与
  `Adaptor2d_Curve2d` 两臂）；全仓 `fn subdivide` **零命中**，`MAX_DEPTH`/`enforce_min_points` 已不存在。
  本条与发现 2 的"自创二分"至此在源码中无残留，仅作历史记录。

### 3. `Color::from_name` 取了 OCCT 的 sRGB 列并四舍五入到 0.01
- 判定：**自创 / 不等价**
- 证据：`crates/occt-core/src/quantity/mod.rs:33` `NameOfColor::Brown=>Self{r:0.65,g:0.16,b:0.16},`
- OCCT 对应：`Quantity_Color.hxx:49-51` `Quantity_Color(const Quantity_NameOfColor theName) : myRgb(valuesOf(theName, Quantity_TOC_RGB))`；`Quantity_ColorTable.pxx:185`
  `RawColor(BROWN, sRGB, 0xA52A2A, 0.647059, 0.164706, 0.164706, RGB, 0.376262, 0.023153, 0.023153)` —— 命名构造函数取的是 **RGB（线性）列 0.376262/0.023153/0.023153**，Rust 给的是 sRGB 列再截成两位小数。
- 影响：数值不同（BROWN 差 ~1.7 倍）。当前 `from_name` 只被自身测试 `quantity/mod.rs:108` 调用 ⇒ 目前仅潜在；一旦用于 XCAF/STEP 颜色写回即写出错误颜色。另 OCCT 有数百个名字，此处仅 23 个。
- 建议：按 `Quantity_ColorTable.pxx` 建全表并取 `RGB` 列，entry 对 `Quantity_Color.hxx:49`。

- **处置（2026-10-06 复核：仍未修）**：`brown` 仍为 `r:0.65,g:0.16,b:0.16`（`quantity/mod.rs:33`）；OCCT 命名构造函数取的是 `Quantity_ColorTable.pxx:185` 的 **RGB 线性列** `0.376262/0.023153/0.023153`，名字表仍只有 23 个。当前无生产调用者，属潜在缺陷。
- **处置（✅ 数值侧已修：2026-10-16，包 P045）**：`Color::from_name` 的 19 条数值全部改为 `Quantity_ColorTable.pxx` 的 **RGB（线性）列**，逐条带行号：`Black :14`、`Blue :171`、`Brown :185`、`Cyan :435`、`Gold :1009`、`Gray :1063`、`Green :1162`、`Magenta :1866`、`Orange :2287`、`Pink :2610`、`Red :2671`、`Yellow :3415`、`White :3456`、`DarkGreen :489`、`DarkOrange :559`、`LightBlue :1425`、`LightGray :1585`、`LightYellow :1815`；`Quantity_Color.hxx:49-51` 的 `valuesOf(theName, Quantity_TOC_RGB)` 语义即此列。原值（sRGB 列截两位，BROWN 差 ~1.7 倍）已删除。同时发现旧枚举里有 **4 个 OCCT 根本不存在的名字** —— `SILVER`/`NEUTRAL`/`DARKBLUE`/`LIGHTGREEN` 在 `Quantity_NameOfColor.hxx` 与 `Quantity_ColorTable.pxx` 中零命中（已按 `rg -F` 逐一核对），这四个自造变体一并删除，余下 19 个变体拼写与 OCCT 一致。**仍 UNPORTED（覆盖面）**：`Quantity_NameOfColor`（`Quantity_NameOfColor.hxx:25-530`，约 500 个 X11 名）与 `Quantity_ColorTable.pxx`（3456 行）的**全表**未移植，现枚举只是其中 19 个；`from_name` 仍无生产调用者，故不做无消费者的全表搬运。门禁：`occt-core --lib` 8 个 `quantity` 用例通过、五 crate `cargo check --offline` 0 error。

### 4. `circle_plane_intersection` 的"共面"分支凭空造点
- 判定：**自创**
- 证据：`crates/occt-core/src/elib/intersect.rs:58-60`
  `if d.abs() < 1e-12 { // Coplanar — full circle` → `return vec![center, clib::circle_value(c, FRAC_PI_2)];`
  另 `:57` `if d.abs() > c.radius + 1e-12`、`:63-66` 自造 `cos_phi` 公式。
- OCCT 对应：**未找到对应分支**。`ElCLib` 无求交函数；`GeomAPI_IntCS`/`IntAna` 的圆-平面走解析求交，共面情形不返回"圆心 + π/2 点"这两点。文件头 `:7` 只写 `Source: inspired by GeomAPI_IntCS`。
- 影响：**返回几何上错误的点集**（共面时 OCCT 语义是整圆/无孤立交点）。若被调用即产出错误交线。
- 建议：改为移植 `IntAna_Quadric`/`GeomAPI_IntCS` 的对应分支；在写出等价分支前标"未移植"。

- **处置（✅ 已完成：T-46，2026-09-20）**：共面分支的凭空造点已删除（`elib/intersect.rs:63-67` 现返回空 = 整圆、无孤立交点），函数整体在 `:52` 标 **UNPORTED**，真实出处指向 `IntAna_Quadric`/`GeomAPI_IntCS`。

### 5. `surface_d2` 对球/环面静默返回零二阶导
- 判定：**自创（静默默认值掩盖失败）**
- 证据：`crates/occt-core/src/elib/surface_eval.rs:82` `/// ... — simplified for planes/cylinders.`；`:100` `SurfaceRef::Sphere(s) => { ...; (p, du, dv, GpVec::zero(), GpVec::zero(), GpVec::zero()) }`（Torus 同 `:104`）
- OCCT 对应：`ElSLib::SphereD2` / `TorusD2` 返回非零 `duu/dvv/duv`；本文件头 `:2` 却写 `Source: ElSLib.cxx D1/D2/Norm functions`。
- 影响：静默给出错误曲率/法向变化；调用方无法察觉（无 `Option`、无 panic）。
- 建议：按 `ElSLib.cxx` 的 `SphereD2`/`TorusD2` 补齐；未补齐前改为返回 `Option`/`Result` 或标"未移植"。

- **处置（✅ 已完成：T-46）**：新增忠实 `surface_eval::{plane,cylinder,cone,sphere,torus}_d2`（球 `ElSLib.cxx:975-1037`、环 `:1039-1100`），`SurfaceRef` 的初等面分支改调它们（`surface_eval.rs:113,131`）；`Surface` trait 默认的 `h=1e-6` 差分就地标 **UNPORTED** 并列出仍继承它的 6 个实现者。

### 6. `Bnd_Sphere::Add` 缺"被包含"分支，`Distance` 语义被改
- 判定：**自创 / 不等价**
- 证据：`crates/occt-core/src/bnd/bsphere.rs:23-25`
  `let new_r = (d + self.radius + other.radius) * 0.5; if new_r <= self.radius { return; } ...`
  `crates/occt-core/src/bnd/bsphere.rs:38` `let d = p.coord.subtracted(&self.center.coord).modulus() - self.radius;`（返回**到球面**距离）
- OCCT 对应：`Bnd_Sphere.cxx:73-96`：`if (myRadius + aDist <= theOther.myRadius) { *this = theOther; return; }`（被包含 → 整体替换，圆心也要换）；`Bnd_Sphere.cxx:64` `Distance(theNode)` 返回**到球心**的 `Modulus()`（到球面的最小距离在 `:56-62` 的 `Distances`）。
- 影响：被包含时圆心不更新 ⇒ 包围球错误（偏心/偏小），会漏检；`distance` 与 OCCT 同名函数返回不同量。当前 `BndSphere` 无仓内调用者 ⇒ 潜在。
- 建议：按 `Bnd_Sphere.cxx:73-96` 补三个分支；`distance` 改名或按 `:64` 实现。

- **处置（✅ 已完成：T-46）**：`add_sphere` 已按 `Bnd_Sphere.cxx:73-101` 补齐"被包含 ⇒ 整体替换（含圆心）"与"包含对方 ⇒ 忽略"两分支（`bsphere.rs:26-31`）；`distance` 改为到**球心**（`:53`），面距另立 `distances`（`:64`）与 `square_distance`（`:58`）。

### 7. RDP 抽稀冒充 `ShapeAnalysis_FreeBoundData`
- 判定：**自创（假出处）**
- 证据：`crates/occt-core/src/geom/polyline_simplify.rs:2` `//! Source: ShapeAnalysis_FreeBoundData, math decimation (RDP).`；`:8` `pub fn rdp_simplify(points: &[GpPnt], tol: f64) -> Vec<usize>`
- OCCT 对应：**未找到对应分支**。`ShapeAnalysis_FreeBoundData` 只有自由边界的数据容器，无 Douglas–Peucker 抽稀；OCCT 无 RDP 实现。
- 影响：**会改变交线几何**。live：`occt-topo/src/intpatch_trace.rs:260-262` 对 `poly.len() > 8` 的交线按 `tol` 抽稀后才建 `IntersectionCurve` —— 抽稀阈值 OCCT 中不存在，抽稀后顶点即交线顶点。
- 建议：`intpatch_trace` 侧改按 `IntPatch` 真实交点序列建线；`rdp_simplify` 若仅诊断用则标"未移植 + 非 OCCT"。

- **处置（✅ 已完成：T-45）**：`polyline_simplify.rs:1-8` 文件头已改为"port-internal / 非 OCCT 翻译"，写明 OCCT 8.0.0 全树无 `Ramer`/`Peucker`/`Douglas` 且 `ShapeAnalysis_FreeBoundData` 不做抽稀，并保留"`intpatch_trace.rs:260-262` 把 RDP 用于交线抽稀 ⇒ 活路径几何偏离"的告警。

### 8. `elib/measure.rs` 整套自造积分/采样，无 `Source:`、无未移植标记
- 判定：**自创（未登记）**
- 证据：`crates/occt-core/src/elib/measure.rs:52` `pub fn simpson<F: Fn(f64) -> f64>(...)`；`:64-76` `curve_arc_length`（累加弦长）；`:111` `point_at_arc_length`（"Walk samples"）；`:133` `surface_patch_area`（中点矩形和）—— **整文件已于 `82e0caf6`（2026-10-14）删除**：`simpson`/`point_at_arc_length`/`surface_patch_area` 在三 crate 内均无残留（`rg` 零命中），仅 `curve_arc_length` 仍有同名件 `occt-core/src/geom/curve_frenet.rs:156`。以上为该文件内的删除前读数
- OCCT 对应：**未找到对应分支**。`ElCLib`/`ElSLib` 无弧长/面积函数；等价物是 `GCPnts_AbscissaPoint`（对弧长积分做 Newton 迭代，带容差）与 `GProp_*`。
- 影响：**会改变数值**。`curve_arc_length` 被 `occt-topo/src/inttools_range.rs:28,175` 调用（该处 `:13,26` 已登记为近似）。同 crate 另有一份重复实现：`geom/curve_frenet.rs:156`（`curve_arc_length`）与 `:116` `arc_length_parameters`（弦长参数化，声称用于 `GCPnts_UniformAbscissa`，而 OCCT 该函数基于精确弧长）。
- 建议：统一换 `GCPnts_AbscissaPoint`（`CPnts_AbscissaPoint.cxx` + `CPnts_MyRootFunction.cxx`）；`measure.rs` 保留部分在文件头写 `UNPORTED`。

- **处置（✅ 已完成：T-50；文件已于 `82e0caf6` 删除）**：`elib/measure.rs:3` 当时在文件头加 **UNPORTED**（真实件 `GCPnts_AbscissaPoint` + `GProp_*`）；整文件随后在 `82e0caf6` 移除，唯一存活件是 `geom/curve_frenet.rs:156 curve_arc_length`（累加弦长，仍待换成 `GCPnts_AbscissaPoint`）。
- **后记（2026-12-05 复核：残留件已不在活路径）**：`geom/curve_frenet.rs:156 curve_arc_length` 与 `:116 arc_length_parameters`
  现**只被自身单测调用**（`curve_frenet.rs:244,251`），`crates/` 内无任何生产调用点；原先的调用方
  `occt-topo/src/inttools_range.rs:178` 已改走 `occt_geom::gcpnts::curve_length_between` = 忠实
  `CPnts_AbscissaPoint::Length`（`gcpnts/length.rs`，文件头 `:303-392` 记 `Init(theC,U1,U2,theEPSILON)`+`AdvPerform`）。
  同批改正 `gcpnts/abscissa.rs:46-48` 的过期注记：`Init(X0,L,Tol)` + `AdvPerform`
  （`CPnts_AbscissaPoint.cxx:436-474`，`Resolution/10` 见 `:453`）**已暴露**，由 `GCPnts_AbscissaPoint::AdvCompute`
  与 `length.rs` 的 tol 重载驱动，并非"未移植"。

### 9. 体素 CSG 被当作布尔实现
- 判定：**自创**（理由写在注释，但无 OCCT 出处、无 UNPORTED）
- 证据：`crates/occt-core/src/geom/csg.rs:2` `//! Simplified voxel-approximation CSG — robust for prototyping.`；`:63-66` `volume() = count_inside * voxel_volume`
- OCCT 对应：**未找到对应分支**。OCCT 无体素布尔（`BRepAlgoAPI_*` + `BOPAlgo_Builder`）。
- 影响：**几何结果随分辨率变化**，非精确布尔。live：`occt-topo/src/solid_union.rs:13,207-229`（消费侧 `:7-10` 已登记为 "deliberate approximations"）。
- 建议：occt-core 侧文件头补 `UNPORTED`；布尔侧指向 `BOPAlgo_Builder` 缺口（与 `_index.md` §1-A5 同族）。

- **处置（✅ 已完成：T-50）**：`geom/csg.rs:4` 与 `geom/mod.rs:3` 均已加 **UNPORTED**，写明 OCCT 无体素布尔、真实件为 `BRepAlgoAPI_*`+`BOPAlgo_Builder`。

### 10. `Poly_MakeLoops::chooseLeftWay` 丢掉了 OCCT 的最小夹角选择
- 判定：**自创（缺分支）**
- 证据：`crates/occt-core/src/poly/make_loops.rs:234-237`
  `pub fn choose_left_way(&self, _node: usize, _seg_index: isize, lst_ind_s: &[isize]) -> isize { /* ponytail: first candidate */ lst_ind_s[0] }`
- OCCT 对应：`Poly_MakeLoops.hxx:223` 基类为纯虚 `= 0`；两个实现都在做夹角选择：`Poly_MakeLoops.cxx:611-676`（3D，取 `aAngleMin`）、`:688-700`（2D，另受 `myRightWay` 控制），仅在 `GetNormal`/`GetLastTangent` 失败时 `return theLstIndS.First()`。Rust 注释"geometric subclasses would pick..."把 OCCT 的**自带分支**说成了子类扩展。
- 影响：环路定向错误 ⇒ 三角化/回路朝向不同。当前 `PolyMakeLoops` 仅被自身测试调用（`make_loops.rs:448,471,489,519`）⇒ 目前死路径。
- 建议：补 `Poly_MakeLoops.cxx:611-676` / `:688-700` 两个实现与 `myRightWay`；在此之前标注"未移植"。

- **处置（✅ 已完成：T-73 + T-76，2026-09-20 第 47 轮）**：`poly/make_loops.rs:285` 现按 `Poly_MakeLoops3D::chooseLeftWay`（`Poly_MakeLoops.cxx:614-678`）、`:351` 的 `choose_left_way_2d` 按 `Poly_MakeLoops2D::chooseLeftWay`（`cxx:692-738`，含 `myRightWay`）落地最小有符号夹角选择，失败才回落 `First()`；同批把 `GpDir2d::Angle` 从无符号 `acos(dot)` 改成 OCCT 有符号分段（`gp_Dir2d.cxx:26-63`，`gp/dir2d.rs:18`）。

### 11. `int/curve_curve.rs` 是 Ericson 线段算法，却标为 `IntCurveCurve`/`IntTools` 移植
- 判定：**自创（假出处）**
- 证据：`crates/occt-core/src/int/curve_curve.rs:2` `//! Source: IntCurveCurve_IntImpCurveCurve, IntTools.`；`:94` `/// Closest points on two 3D segments (Ericson, Real-Time Collision Detection).`；`:29` 自造阈值 `cross.square_magnitude() <= tol * tol * l1 * l1 * l2 * l2`
- OCCT 对应：**未找到对应分支**。`IntCurve_IntImpConicParConic` / `IntCurveCurve_IntImpCurveCurve` 建在参数曲线 + `math_FunctionAllRoots`/`Extrema` 上（见 `intcurve/mod.rs:20-73` 的未移植清单），不做"线段夹紧最近点"。
- 影响：与 OCCT 交点/容差判定不同（`EPS=1e-14`、`tol²l1²l2²` 门限 OCCT 中不存在）。
- 建议：文件头改为"非 OCCT；线段近似"，真实交线走 `intana2d/` 与 `intimpargen/intersector.rs`（已移植）。

- **处置（✅ 已完成：T-45）**：`int/curve_curve.rs:1-6` 文件头已改为"port-internal / Ericson 最近点原语，非 `IntCurveCurve_IntImpCurveCurve`/`IntTools` 翻译"，并指向真实 OCCT 路径（`IntImp_CurveCurve` + `Extrema`）。

### 12. `convert/` 包假借 OCCT `Convert/` 之名，实为 GIS/坐标换算自造件
- 判定：**自创（假出处）**
- 证据：`crates/occt-core/src/convert/mod.rs:1` `//! Coordinate system conversions. Source: `Convert/``；`crates/occt-core/src/convert/mapproj.rs:1`（Mercator/等距/Lambert/UTM）；`crates/occt-core/src/convert/advanced.rs:52`（Rodrigues 旋转）
- OCCT 对应：`src/FoundationClasses/TKMath/Convert/` 只有 28 个 B 样条转换类（`Convert_CircleToBSplineCurve`、`Convert_CompPolynomialToPoles`…），**没有**极坐标/柱坐标/球坐标/地图投影的任何一个。
- 影响：非 OCCT 语义；`mapproj.rs`（`:1-59`）整块属 GIS 领域，OCCT 无对应物。仓内无生产调用者。
- 建议：拆包：B 样条转换按 `Convert/` 移植；其余移到非 `Source: Convert/` 的辅助模块并标注"非 OCCT"。

- **处置（✅ 已完成：T-45）**：`convert/mod.rs:1-6` 文件头已改成"`advanced.rs`/`mapproj.rs` 为 port-internal（非 OCCT 翻译）"，并列出 OCCT `Convert/` 包真实的 18 个 B 样条转换类作为对照。

### 13. `cslib/mod.rs` 的 `classify_point`/`sphere_normal` 在 OCCT `CSLib` 中不存在
- 判定：**自创（假出处）**
- 证据：`crates/occt-core/src/cslib/mod.rs:1` `//! Classifier for parametric surfaces. Source: `CSLib/``；`:24-33` `classify_point(...)` 用"平面投影符号"分类；`:36-41` `sphere_normal`
- OCCT 对应：OCCT `CSLib` 只有 `CSLib::Normal` / `DNNormal` / `Class2d` / `NormalPolyDef`（本 crate 的 `cslib/{normal,dn_normal,class2d,poly_def}.rs` 才是移植件）。**没有** `classify_point`。
- 影响：分类结果与 `BRepClass3d_SolidClassifier` 不同（后者是本仓已有忠实件）。仓内无外部调用者。
- 建议：删除或标注"非 OCCT 辅助函数"，文件头去掉 `Source: CSLib/`。

- **处置（✅ 已完成：T-45）**：`cslib/mod.rs:1-6` 文件头已改为"CSLib 移植件 + port-internal 分类器"，`classify_point`/`sphere_normal` 标注为非 OCCT 辅助函数。

### 14. `gprop/mod.rs` 的网格 `GProperties` 与真实移植件 `gprop/gprops/` 并存
- 判定：**自创（假出处）**
- 证据：`crates/occt-core/src/gprop/mod.rs:1` `//! ... Source: `GProp/``；`:27-42` `add_triangle(...)` 用 `idx(a)+idx(b)+idx(c)` 的 4 顶点对称和算惯量（`:37`）；`:71-78` `mesh_volume` 四面体和
- OCCT 对应：**未找到对应分支**。`GProp_GProps`/`GProp_SelGProps`/`GProp_VelGProps` 是解析积分（本 crate 已移植于 `gprop/gprops/props.rs:479,539,626`，且那些函数头**明确**写 "approximated by planar triangular facets"）。
- 影响：质量/惯量随三角化变化。live 仅 `centroid_of_points`（`occt-topo/src/brep_gprop.rs:17`）。
- 建议：`gprop/mod.rs` 改为薄层委托 `gprop/gprops/`；`GProperties` 若保留则标注"三角面近似，非 `GProp_GProps`"。

- **处置（✅ 已完成：T-45）**：`gprop/mod.rs:3-6` 文件头已加 **UNPORTED**，写明 `GProperties`（三角面质量属性）不是 OCCT `GProp/` 包的翻译，真实件是 `GProp_GProps`/`GProp_SelGProps`/`GProp_VelGProps`（本 crate 已移植于 `gprop/gprops/`）。

### 15. `bnd/`：两处 `Source:` 指向并不含该功能的 OCCT 头
- 判定：**自创（假出处）**
- 证据：`crates/occt-core/src/bnd/obb_pca.rs:1` `//! PCA-based OBB computation. Source: Bnd_OBB + Jacobi eigenvalue decomposition.`（`:7` `compute_obb_pca`）；`crates/occt-core/src/bnd/intersect.rs:1` `//! ... Source: Bnd_Tools`（`:6` `ray_box_intersect`、`:25` `box_box_distance`）
- OCCT 对应：`Bnd_OBB.hxx:54,61,85` 只有 3 个构造函数（空、显式参数、`Bnd_Box`），**无 PCA/点云拟合**；`Bnd_Tools.hxx:24-42` 只有 `Bnd2BVH` 两个转换函数，**无** ray-box / box-box。射线求交在 OCCT 属 `BVH_Tools::RayBoxIntersection`。
- 影响：无（两文件均无生产调用者，`compute_obb_pca` 只有自身测试）。风险在于出处误导后续审查。
- 建议：改标真实出处（`Bnd_OBB.hxx` 的 3 个 ctor 用 `Bnd_OBB`，PCA 部分写"非 OCCT"；ray-box 指向 `BVH_Tools.hxx`）。

- **处置（✅ 已完成：T-45）**：`bnd/obb_pca.rs:1-7` 文件头已改为"port-internal PCA OBB，非 `Bnd_OBB`"，并写明 `Bnd_OBB.hxx` 只有 3 个 ctor、OBB 轴向由调用方给定；`bnd/intersect.rs` 的 ray-box 已指向 `BVH_Tools::RayBoxIntersection`。

## 3. 已登记的等价替换（可接受，仍列出）

| 位置 | 登记内容 | 备注 |
|---|---|---|
| `io/obj.rs:1-9` | "not a port of an OCCT class" + 列出 `RWObj_*` 真实类名 | 登记完整 |
| `io/stl.rs:1` / `io/ply.rs:1` | `Source: RWStl/RWPLY (simplified)` | 有理由、无行号 |
| `kernel/osd.rs:114-126` | `sha1_hex` = FNV-1a，`ponytail: placeholder ... NOT cryptographic` | **不等价**（非 SHA-1），已登记故列此 |
| `bvh/bvh_query/mesh_queries.rs:365-408` | BVH 探测→全扫描回退，`ponytail:` 说明理由 | 结果仍正确，仅性能 |
| `poly/merge_nodes.rs:176` / `gp/ax1.rs:55` / `gp/quaternion.rs:140` / `gp/trsf.rs:298` | `ponytail:` 实现选择说明 | 不改变结果 |
| `elib/clib.rs:177-196` | `circle2d_parameter` 退化时返回 `0.0` 而非 OCCT 的 `Standard_ConstructionError` | 出口语义不同，已写明 |
| `elib/clib.rs:46-55` | `ellipse_value` 符号修正 + ATU01038 实证 | 修正**向 OCCT 对齐**，非自创 |
| `geom/curve_interp3d.rs:1-6` | Catmull–Rom 明示为"plus ... helpers"、非 `GeomAPI` | 非 OCCT 但已声明；仅测试调用 |

## 4. 抽样逐行对读结果（3–5 处要求的扩展版，共 7 处）

| Rust | OCCT | 结论 |
|---|---|---|
| `elib/clib.rs:213-229` `circle_parameter` | `ElCLib.cxx:1199-1222` | **忠实**（含两个 `gp::Resolution()` 门与 `normalizeAngle`） |
| `elib/clib.rs:200-210` `normalize_angle` | `ElCLib.cxx:56-72` | **忠实**（双 `while` + `RESOLUTION` 收边） |
| `math_direct_poly_roots.rs:47-75` `refine_root` | `math_DirectPolynomialRoots.cxx:92-120` | **忠实**（迭代界、双重 break、更优解回退一致） |
| `gcpnts_perform.rs:317-333` `1.5/0.75*dusave` | `GCPnts_TangentialDeflection.cxx:836-857` | **忠实**（解决 `_index.md:109` 的待核项） |
| `intana2d/ana_intersection.rs:27-80` 状态器 | `IntAna2d_AnaIntersection.lxx:17-83` | **忠实**（`done` 断言、1-based `Point`） |
| `bnd/bsphere.rs:19-29` `add_sphere` | `Bnd_Sphere.cxx:73-96` | **不等价** → 发现 6 |
| `poly/make_loops.rs:234` `choose_left_way` | `Poly_MakeLoops.cxx:611-676,688-700` | **缺分支** → 发现 10 |

## 5. 未发现自创的区域（附证据）

- `bspl/`（30 文件）、`gp/`（**40 文件**，2026-10-06 实测）、`math_*`（8 文件）、`intana2d/`、`intres2d/`、`intf/`、`intcurve/`、`intimpargen/`、`elib/{clib,clib2d,slib}.rs`：198 条 `Source:` 中绝大多数集中于此，且抽查的 4 个函数逐行一致；`intcurve/mod.rs:20-73` 与 `intf/mod.rs:6-14` 的未移植清单**逐文件给了字节数**，属高质量登记。
- `cslib/{normal,dn_normal,class2d,poly_def}.rs`：`CSLib.cxx:84-151/183-387/391-568` 行号可核。
- `gprop/gprops/`：解析件与近似件在注释里分开标注（`gprops/props.rs:479,539,626`）。
- `poly/{connect,merge_nodes,triangulation_full}.rs`：控制流有 `Poly_Connect.cxx`/`Poly_MergeNodesTool.cxx` 出处；`merge_nodes.rs:176` 的 `ponytail` 只是预分配提示。
- 规则禁令专项（面积比/长度滤边/体积门）：本轮 40 条关键词命中中未出现用于生产判定的此类谓词（与 `_index.md:108` 一致）。
- **未逐项核对**（建议下轮）：`bnd/sortbox.rs`（`Bnd_BoundSortBox` 的网格划分方式与本实现 `new(elements,nx,ny,nz)` 不同，需回读 `.cxx`）、`geom/` 其余文件（`delaunay.rs`/`triangulate.rs`/`fit*.rs`/`polygon_*.rs`/`mesh_analysis.rs`/`curve_ops3d.rs`：均为无行号的自造几何辅助，属"整个 `geom/` 包不是移植件"这一系统性事实，非单点缺陷）。
- **2026-10-06 补记（T-104 / §9.588、T-106 / §9.601、§9.614–§9.623）**：① **`AdvApprox` 机械件整体搬迁**：`crates/occt-geom/src/adv_approx/` 已不存在，改为 `crates/occt-core/src/adv_approx/`（`mod.rs:6-11` 汇总 `cutting`/`simple`/`approx`），`crates/occt-geom/src/lib.rs:76` 改为 `pub use occt_core::adv_approx;`；同批在 `adv_approx/approx.rs:201`（`impl` 于 `:436`）新增 `ApproxAFunction2d`（2D 版 `AdvApprox_ApproxAFunction`，供 `Geom2dConvert_ApproxCurve` 使用）。② **`gp/` 本原变换/设置器正本清源**：新增 `gp/euler_sequence.rs`（`GpEulerSequence` 枚举 + `translate_euler_sequence`，对齐 `gp_EulerSequence.hxx` 与 `gp_Quaternion.cxx:191-296`）；`gp/trsf.rs:52,59` 拆出 `h_vectorial_part`（齐次）/`vectorial_part`，`:189` 新增 `get_mat4`；`gp/gtrsf.rs:173,317,339` 的 `vectorial_part`/`get_mat4`/`set_mat4`；`gp/trsf2d.rs:14,126` 与 `gp/gtrsf2d.rs:115` 的 2D 对应件；`gp/dir.rs:175,228`、`gp/dir2d.rs:79` 的方向变换改走 `h_vectorial_part()`。③ **`DumpJson`/`InitFromJson` 显式 UNPORTED**：端口无 `Standard_Dump` 框架，故 `gp/mat.rs`、`gp/trsf.rs`、`gp/gtrsf.rs` 就地标注（OCCT 出处 `gp_Mat.cxx:338`、`gp_Trsf.cxx:943-960`/`:964-1009`、`gp_GTrsf.cxx:202`）。


## 2026-12-05 补记（P3-2）：Message_ProgressScope / Message_ProgressRange / Message_ProgressIndicator 移植

- **新件**：`crates/occt-foundation/src/message/progress.rs`（`message/mod.rs` 导出 `ProgressIndicator` / `ProgressObserver` / `ProgressRange` / `ProgressScope` / `ScopeData`），逐行对照 `Message_ProgressScope.hxx:194-595`、`Message_ProgressRange.hxx:39-137`、`Message_ProgressIndicator.hxx:60-163` + `.cxx:20-54`。
- **数值语义**：`localToGlobal`（`hxx:550-565`，含无穷 scope 的双曲律 `portion*x/(1+x)`）、`Value`（`hxx:568-593`，`Confusion` 修正 + `ceil`）、`Next`（`hxx:521-537`）、`Close`（`hxx:492-512`）、`Increment`（`hxx:150-163`，位置更新与 `Show` 在同一临界区）。
- **所有权映射**：OCCT 用裸指针 `myParent` / `myProgress` 并要求「子 scope 生命期短于父」（`hxx:44-49`）；端口把两者换成 `Arc<ScopeData>` / `Weak<IndicatorShared>`，`myWasUsed` 的「拷贝即解除武装」（`hxx:52-61`、`:440`）用 `AtomicBool` 保留，故 `Next()` 的 range 可跨线程（`hxx:58-68` 的并行模式）且不会悬垂。
- **未移植**：`Message_ProgressSentry`（`Message_ProgressSentry.hxx:26-56`）在 8.0.1 已弃用，只是 `Message_ProgressScope` 的别名。
- **首个接线点**：`crates/occt-exchange/src/step_caf_control/writer/transfer.rs` 的 `CafWriter::transfer_labels_with_progress`（`transfer_labels` 以空 range 转发）——`Message_ProgressScope aPS(theProgress, "Labels", theLabels.Length())`（`STEPCAFControl_Writer.cxx:637`）、循环条件 `aPS.More()`（`:638-639`）、每轮 `aPS.Next()`（`:639`）、multifile 分支的 `Message_ProgressScope aPS1(aRange, nullptr, 2)` 与 `aPS1.UserBreak()`（`:745-750`）、循环后的 `aPS.UserBreak()`（`:759-762`）。
- **门禁**：`cargo check --workspace --offline` 0 errors；`occt-foundation` 21/0、`occt-exchange` 128/0、`step_obj_gates` 4/4。
- **余项（第四批后更新）**：`XSControl_Reader` / `XSControl_TransferReader` / `Transfer_TransferOutput` / `Transfer_ProcessFor*` / `TransferBRep_Reader` / `XSControl_*Writer` / `STEPControl_Writer` / `STEPCAFControl_Reader` / `STEPCAFControl_Writer` / `IGESCAFControl_Writer` / `STEPControl_Actor{Read,Write}` / `TopoDSToStep_Builder` / `TopoDSToStep_Make{BrepWithVoids,FacetedBrep,FacetedBrepAndBrepWithVoids,ManifoldSolidBrep,ShellBasedSurfaceModel,TessellatedItem}` / `StepToTopoDS_Translate{Shell,Solid}` / `StepToTopoDS_Builder`（GeometricSet / BrepWithVoids / SBSM）/ `IGESToBRep_Actor` / `IGESToBRep_CurveAndSurface`（Group / SubfigureDef）/ `IGESToBRep_BRepEntity`（Shell / ManifoldSolid）已接线；仍待接：`STEPControl_ActorRead` 的 ProductDefinition / CDSR / SRR / CGRR 四个重载、`StepToTopoDS_Translate{Edge,EdgeLoop,Face,Vertex,PCompositeCurve}` 等单实体翻译器、`IGESToBRep_Reader::Transfer(num)` 的 `aPS("OneEnt", 2)`（本端口无该入口）、`RWStl_*`（本端口无 `RWStl` 对象模型）、IGES 写侧 `BRepToIGES_*` / `IGESControl_Writer::AddShape`（无 `AddShape(shape, theProgress)` 入口）、`XSAlgo_ShapeProcessor::ProcessShape`（缺 `ShapeProcess::Perform` 总入口）、`STEPConstruct_*` 与 `StepData_StepReaderData` / `StepData_StepWriter` 的下层循环。

### 2026-12-05 补记（P3-2 第二批）：数据传输链路的 range 贯穿

- **`user_break` 忠实度修正**：`ProgressRange::user_break` 不再看 `myWasUsed`。OCCT `Message_ProgressRange.hxx:122-126` 只查 `myParentScope` 与指示器，`UserBreak()` 在被 `TP.Transfer(obj, theProgress)` 拷贝解除武装后**仍然有效**——`XSControl_TransferReader.cxx:1023-1027` 正是靠这一点在传入 range 后再判 break。`ProgressScope::new` 相应改为收 `&ProgressRange`（对应 `const Message_ProgressRange&` + `mutable myWasUsed`，`hxx:425-443`）。
- **`Transfer_ProcessForTransient` / `_ForFinder`**：`transferring_with_progress` 在 `TransferProduct` 之后判 `theProgress.UserBreak() -> None`（`_0.cxx:930-933` / `:938-941`）；`transfer_product` 建 `Message_ProgressScope aScope(theProgress, nullptr, 1, true)`（`:984` / `:997`）并把 `aScope.Next()` 交给 actor（`:989` / `:1002`）；finder 侧另有 `aScope.UserBreak()` 早退（`:1014-1017`）。
- **actor 接口**：`ActorOfTransientProcess::transfer` / `ActorOfFinderProcess::transfer` 增 `theProgress: &ProgressRange`（`Transfer_ActorOfProcessForTransient.cxx` 的 `Transferring(start, TP, theProgress)`）；实现件 `ActorRead` / `ActorWrite`（STEP、IGES）均接参数。`STEPControl_ActorRead.cxx:365-368` 的 11 个 `TransferEntity` 重载在本端口不存在独立函数，故 range 到此为止，注释写明；break 仍由上一层 `Transferring` 捕获。
- **`Transfer_TransferOutput`**：`transfer_with_progress`（`Transfer_TransferOutput.cxx:63-88`）、`transfer_roots_graph_with_progress`（`:119-138`，`aPS` 于 `:126`、循环于 `:127`、`Transfer(ent, aPS.Next())` 于 `:132`）、`transfer_roots_with_progress`（`:94-117`）。
- **`XSControl_TransferReader`**：`transfer_one_with_progress`（`cxx:972-1048`，`UserBreak -> 0` 于 `:1024-1027`）、`transfer_list_with_progress`（`cxx:1052-1132`，`aPS` 于 `:1107`、`aPS.More()` 于 `:1108`、`aPS.Next()` 于 `:1111`）、`transfer_roots_with_progress`（`cxx:1138-1208`，`UserBreak -> -1` 于 `:1182-1185`）。
- **`XSControl_Reader`**：`transfer_one_root_with_progress` / `transfer_one_with_progress`（`cxx:200-210`）、`transfer_entity_with_progress`（`cxx:214-235`）、`transfer_list_with_progress`（`cxx:239-269`，`aPS` 于 `:253`、`More()` 于 `:254`、`Next()` 于 `:257`）、`transfer_roots_with_progress`（`cxx:273-298`，`aPS("Root")` 于 `:282`、循环于 `:283`、`Next()` 于 `:286`）。
- **写侧**：`XSControl_Controller::transfer_write_shape_with_progress` / `transfer_write_transient_with_progress`（`XSControl_Controller.cxx:335-354` / `:302-319`），`TransferFinder` 的 `theFP->Transfer(theMapper, theProgress)`（`:279`）；`XSControl_TransferWriter::transfer_write_shape_with_progress`（`cxx:147-193`）；`XSControl_WorkSession::transfer_write_shape_with_progress`（`cxx:545-575`）；`XSControl_Writer::transfer_shape_with_progress`（`cxx:71-77`）；`STEPControl_Writer::transfer_with_progress`（`STEPControl_Writer.cxx:100-160`，`TransferWriteShape(sh, compgraph, theProgress)` 于 `:159`）。
- **CAF 读侧**：`CafReader::transfer_with_progress` / `transfer_one_root_with_progress`（`STEPCAFControl_Reader.cxx:375-390`）、`transfer_into_with_progress`（`cxx:526-827`，`aPSRoot(nullptr, 2)` 于 `:546`、`UserBreak -> false` 于 `:564-567`）。本端口一次 `read_step` 转移整模型，没有 `reader.TransferOneRoot(i, aPS.Next())` 的逐根循环，故第一阶段只 `aPSRoot.Next()` 一次并在阶段结束时关闭，注释写明；第二阶段（extern refs，`cxx:650-740`）仍是 UNPORTED。
- **`TopoDSToStep_Builder`**：`init_with_progress`（`TopoDSToStep_Builder.cxx:62-243`）：shell 分支 `aPS(nullptr, tess!=0 ? 2 : 1)`（`:107`）、face 计数（`:110-113`）、`aPS1(aPS.Next(), nullptr, nbshapes)`（`:114`）、循环 `More()`（`:115`）、`if (!aPS1.More()) return;`（`:137-140`）；face 分支 `aPS(nullptr, 1)`（`:208`）+ `MkTessFace.Init(..., aPS.Next())`（`:211`）。`TopoDSToStep_MakeShellBasedSurfaceModel` / `MakeFacetedBrep` / `MakeManifoldSolidBrep` / `MakeBrepWithVoids` 本身不接 range（OCCT 同），仍走默认 `init`。
- **`TopoDSToStep_MakeTessellatedItem`**：`init_face_with_progress`（`cxx:118-195`，`UserBreak` 早退于 `:126-129`）、`init_shell_with_progress`（`cxx:201-271`，`UserBreak` 于 `:210-213`、`aPS(nullptr, aNbFaces)` 于 `:221`、循环于 `:224`）。
- **`STEPControl_ActorWrite`**：`transfer_shape` 增 range：`aPSRoot(nullptr, 2)`（`cxx:833`）、非流形子分支 `aPS(aPSRoot.Next(), nullptr, aNMItemsNb)`（`:964-970`）、`aPSRoot.UserBreak -> None`（`:981-984`）、主循环 `aPS(aPSRoot.Next(), nullptr, nbs)`（`:1122`）、逐项 `aPS1(aPS.Next(), nullptr, 2)`（`:1146`）与 `aPS1.UserBreak -> None`（`:1162-1165`）、CompSolid 的 `TransferCompound(..., aPSRoot.Next())`（`:1085`）、模块装配的 `TransferCompound(..., theProgress)`（`:830`）；`transfer_compound` 的 `aPS(nullptr, nbs)`（`:1836-1838`）+ `TransferSubShape(..., aPS.Next())`（`:1843-1850`），`transfer_sub_shape` 把 range 原样交给 `TransferShape`（`:1960`）。
- **未接（同批确认）**：`XSAlgo_ShapeProcessor::ProcessShape(shape, flags, theProgress)`（`XSAlgo_ShapeProcessor.cxx:73` 转 `ShapeProcess::Perform`）在本端口没有 `ShapeProcess::Perform` 这一总入口（算子循环在 `xs_algo::shape_processor::process_shape`），故 `STEPControl_ActorWrite.cxx:1160` 的 `aPS1.Next()` 无内层可传，`transfer_shape.rs` 就地注明。
- **门禁**：`cargo check --workspace --offline` 0 errors；`occt-foundation` 21/0、`occt-exchange` 128/0、`step_obj_gates` 4/4（87.03s）。

### 2026-12-05 补记（P3-2 第三批）：`StepToTopoDS_*` 读侧拓扑翻译与 tessellated 的 range

- **载体**：端口把读侧拓扑翻译收在一个共享 `Resolver` 上（`step/transfer/resolver.rs`），不像 OCCT 那样每个 `StepToTopoDS_Translate*` 对象带 `theProgress` 形参。故新增 `Resolver::progress: RefCell<ProgressRange>` 字段（`resolver.rs:49-63`）+ `set_progress` / `progress_scope`（`read_topology/resolver_context.rs:53-72`）：父 scope 用 `a_ps.Next()` 替换该单元，再由下一层 `progress_scope` 消费——与 `.cxx` 的 by-value `theProgress` 手工传参等价（`Builder.cxx:355` 的 `aPS(aPSRoot.Next(), ...)`）。
- **`TranslateShell` 面循环**：`resolve_shell_faces` 建 `Message_ProgressScope("Face", NbFc)`（`StepToTopoDS_TranslateShell.cxx:80`），循环条件 `PS.More()`、每轮 `PS.Next()`（`:81`）。`MANIFOLD_SOLID_BREP` 的 range 直传（`Builder.cxx:140`）在此落地——本端口 `resolve_solid_shells` 转 `resolve_shape(outer)` 即进入该面循环。
- **`Init(BrepWithVoids)`**：`resolve_brep_with_voids_shells` 建 `aPS("Shell", NbVoids+1)`（`Builder.cxx:196`）；外层壳取 `aPS.Next()`（`:208`），每个 void 取 `aPS.Next()`（`:232`），循环条件 `anIt.More() && aPS.More()`（`:225-229`）。
- **`Init(ShellBasedSurfaceModel)`**：`resolve_shell_based_surface_model` 建 `PS("Shell", Nb)`（`Builder.cxx:415`），每边界取 `PS.Next()` 后交给 `myTranShell.Init(..., aRange)`（`:418-420`），循环条件 `PS.More()`（`:417`）。
- **`Init(GeometricSet)`**：`Builder::init_geometric_set` 建 `aPS(nullptr, nbElem)`（`cxx:718`），循环条件 `aPS.More()`、每轮 `aPS.Next()`（`:719-721`）。
- **tessellated**：`translate_tessellated_shell` 建 `aPS("Face", HasTopologicalLink ? aNb+1 : aNb)`（`StepToTopoDS_TranslateShell.cxx:142-143`），循环 `More()` / `Next()`（`:164`）；`translate_tessellated_solid` 建 `aPS("Face", aNb)`（`StepToTopoDS_TranslateSolid.cxx:64-65`），循环 `More()` / `Next()`（`:92`）。`init_tessellated_shape` / `Builder::init_tessellated` 透传。
- **`STEPControl_ActorRead` 主线**：`transfer_shape` 增 `the_progress`（`cxx:2185`），分派到
  `TransferEntity(ShapeRepresentation)`（`cxx:987`）——`transfer_shape_representation` 建 `aPSRoot("Sub-assembly", isManifold ? 1 : 2)`（`:1057`）、`aPS("Transfer", nb)`（`:1058`）、逐项 `aRange = aPS.Next()`（`:1062`）后 `TransferShape(anitem, ..., aRange)`（`:1115`），非流形分支 `aPS1("Process", 1)`（`:1139`）；
  `OldWay`（`cxx:1636`）——`aPSRoot(nullptr, 2)`（`:1663`）+ `aPSRoot.Next()` 交给 UsedRepresentation（`:1673-1675`）；
  `TransferEntity(GeometricRepresentationItem)` / `(FaceSurface)`（`cxx:1774` / `:2097`）——range 直达 `Builder::init_geometric_item`；
  `TransferEntity(MappedItem)`（`cxx:1972`）——`aPSRoot(nullptr, 2)`（`:1992`）后以同一（已用尽）range 转 `maprep`（`:1996`）。
- **未接（本批确认）**：`TransferEntity(ProductDefinition)`（`cxx:1507`）、`(CDSR)`（`cxx:859`）、`(ShapeRepresentationRelationship)`（`cxx:1339`）、`(CGRR)`（`cxx:618`）在本端口尚无 range 形参，内层 scope 以空 range 建立（惰性），注释注明对应 `.cxx` 行；`XSAlgo_ShapeProcessor::ProcessShape` 同前批（无 `ShapeProcess::Perform` 总入口）。
- **`RWStl` 未移植**：`crates/occt-geombase/src/io/stl.rs` 是无对象模型的纯函数（`parse_ascii_stl` / `write_binary_stl` / `write_ascii_stl`），没有 `RWStl` 类与 `theProgress` 形参；`RWStl.cxx:312` / `:382` 的 `aPS("Triangles", NBTriangles)` 无处挂接。归入未移植，不为此改写 `occt-geombase` 的公共 API。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`occt-exchange` 128/0；`step_obj_gates` 4/4（200.71s）。

### 2026-12-05 补记（P3-2 第四批）：`TopoDSToStep_Make*` 写侧翻译器与 IGES 读侧 range

- **写侧 `TopoDSToStep_Make*`**：`make_for_mode` 增 `the_progress`（`step/topo_to_step/mod.rs`），由 `ActorWrite::transfer_shape` 的 `aPS1.Next()` 提供——OCCT 在每个 maker 的构造处都传 `aPS1.Next()`（`STEPControl_ActorWrite.cxx:1194-1198`、`:1213`、`:1245`、`:1280`、`:1330`、`:1370`、`:1400`）。`aPS1`（`nullptr, 2`）的第一档被 `ProcessShape` 吃掉（`cxx:1160`），本端口保留取档动作、把 range 直接释放（`XSAlgo_ShapeProcessor::ProcessShape` 无 progress 入口，同前批结论）。
  - `MakeBrepWithVoids::from_solid`：`aPS(nullptr, nbshapes)`（`TopoDSToStep_MakeBrepWithVoids.cxx:100`），循环 `It.More() && aPS.More()`（`:101`），每壳 `aPS.Next()` 交给 `StepB.Init`（`:114`）。
  - `MakeManifoldSolidBrep`（`from_solid` / `from_shell` / `make_manifold_solid_brep`）：`StepB(..., theProgress)`（`cxx:54` / `:100` / `:129`）+ `theProgress.UserBreak()` 早退（`:55`、`:107`、`:153`）。
  - `MakeFacetedBrep::from_solid`：`StepB(..., theProgress)`（`cxx:56` / `:121`）+ `UserBreak` 早退（`:57`、`:122`）。
  - `MakeShellBasedSurfaceModel`：`from_face` / `from_shell` 直传 `theProgress`（`cxx:75`、`:140`）+ `UserBreak`（`:76`、`:141`）；`from_solid` 建 `aPS(nullptr, nbshapes)`（`:220`）、循环 `It.More() && aPS.More()`（`:221`）、每壳 `aPS.Next()`（`:228`），循环后 `if (!aPS.More()) return;` 丢弃结果（`:250-253`）。
  - `MakeFacetedBrepAndBrepWithVoids::from_solid`：本批按 `.cxx` 重写（原实现是「转 `MakeBrepWithVoids` 再改名」，丢掉了该 maker 自己的分支）。现照 `cxx:52-193`：`OuterShell` 为空即整段跳过；`aPS(nullptr, nbshapes)`（`:86`）、循环 `It.More() && aPS.More()`（`:87`）、每壳 `aPS.Next()`（`:91`）、`StepB.Init(CurrentShell, aTool, FP, false, aLocalFactors, aRange)` 始终写 `false`（`:97`，不再沿用 `WriteTessellated`）、非封闭壳 `SendWarning` 后跳过（`:125-131`）、void 以 `OrientedClosedShell(..., true)` 包装（`:147`，原实现误用 `false`）、`if (!aPS.More()) return;`（`:135-138`）、`TessellatedSolid` 汇总各壳 tess item（`:152-183`）。
- **`TransferBRep_Reader`**：新增 `transfer_roots_with_progress` / `transfer_one_with_progress` / `transfer_list_with_progress`（`transfer_brep/reader.rs`），原三入口以空 range 转发。`TransferRoots` 把 range 交给每个 root transfer（`TransferBRep_Reader.cxx:171`）、`Transfer(num)` 直传（`:195`）、`TransferList` 建 `aPS(nullptr, nb)`（`:221`）+ `aPS.More()` / `aPS.Next()`（`:222`、`:224`）。
- **IGES 读侧**：
  - `IGESToBRep_Actor::Transfer`：`aPS("Transfer stage", 2)`（`IGESToBRep_Actor.cxx:164`），两档分别是 `CAS.TransferGeometry(ent, aPS.Next())`（`:196`）与 `ProcessShape(..., aPS.Next())`（`:217`，后者同前批：无 progress 入口，取档后释放）。
  - `IGESToBRep_Reader::TransferRoots` 的 `PS("Root", nb)`（`IGESToBRep_Reader.cxx:376`）、`PS.More()`（`:377`）、每 root `PS.Next()` 交给 `TP.Transfer(ent, aRange)`（`:379`、`:400`）落到 `XSControlReader::transfer_roots_with_progress`。
  - `IGESToBRep_CurveAndSurface`：`transfer_geometry` 增 `theProgress` 形参；408 臂原样转发（`cxx:290-292`）；308 臂 `PS("Subfigure item", NbEntities)`（`:320`）+ `PS.More()` / `PS.Next()`（`:321`、`:323`）；402 臂 `PS("Group item", NbEntities)`（`:387`）+ `PS.More()` / `PS.Next()`（`:389`、`:390`）。
  - `IGESToBRep_BRepEntity`：`TransferShell` 建 `aPS("Face", nbfaces)`（`:575`）、循环 `iface <= nbfaces && aPS.More()`、每轮尾 `aPS.Next()`（`:576`）；`TransferManifoldSolid` 把同一 range 交给外层壳的 `TransferShell`（`:640`），void 循环建 `aPS(nullptr, nbshell)`（`:657`）+ `aPS.Next()` 交给每个 `TransferShell(voidshell, aPS.Next())`（`:660`）。
- **IGES CAF 写侧外层**：`IgesCafWriter::transfer_with_progress`（`iges_caf_control/writer.rs`，`transfer` 以空 range 转发）——`aPS("Labels", labels.Length())`（`IGESCAFControl_Writer.cxx:191`）、循环 `aPS.More()` 与 `AddShape(shape, aPS.Next())`（`:192-198`）。每 label 的 `AddShape` 在本端口是一组 emitter，没有 progress 入口，故 range 止于 label 循环（同 `STEPCAFControl_Writer` 首批做法）。
- **本批确认不可接**：IGES 写侧 `IGESControl_Writer::AddShape` 的 `aPS(nullptr, 2)`（`IGESControl_Writer.cxx:106`）与 `BRepToIGES_BRShell` / `_BRSolid` / `BRepToIGESBRep_Entity` 的 7 个 scope 在本端口没有对应对象模型——`crates/occt-exchange/src/iges/` 是一组直接产出 80 列卡片的 emitter（`IgesWriter::finish() -> String`），没有 `AddShape(shape, theProgress)` 入口，也没有 `BRepToIGES_BREntity` 会话。归入未移植，不改写 `iges` 的公共 API。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`occt-exchange` 128/0；`step_obj_gates` 4/4（141.72s）；`boolean_mesh_exchange_gates` 7/7（含 IGES 写 `real_brepmesh_and_iges`）；`iges_read_obj` 对 `data/iges/bearing.iges`（v=8030 f=9624）与 `data/iges/hammer.iges`（v=2465 f=3136）仍出网格。

### 2026-12-05 补记（P3-2 第五批）：`STEPControl_ActorRead` 全部 `TransferEntity` 重载的 range

- **`TransferEntity(GeometricRepresentationItem)`**（`cxx:1773-1970`）：`aPS("Transfer stage", isManifold ? 2 : 1)`（`:1815`），第一档 `aPS.Next()` 交给 `init_geometric_item`（`:1821`），`aPS.UserBreak()` 返回空 `ShapeBinder`（`:1922`）。端口把 `transfer_geometric_item` 拆成「开 scope」+ `init_geometric_item`（`transfer_shape/geometric_item.rs`），使 `TransferEntity(FaceSurface)`（`:2097-2190`）能按 `.cxx` 直接调 `init_geometric_item` 而不多开一层 scope。
- **`TransferEntity(ProductDefinition)`**（`cxx:617-855`）：`PS("Part", nbEnt)`，`nbEnt = listSDR.Length() + listNAUO.Length()`（`:705`、`:710`，与 `:706-708` 的空表早退一致）。NAUO 循环条件 `nbNauo <= Length() && PS.More()`（`:715`），每项 `aRange = PS.Next()`（`:728`）交给 `TransferEntity(NAUO, ..., aRange)`（`:730`）；SDR 循环同样加 `PS.More()`（`:761`），每项 `aPS1(PS.Next(), nullptr, 2)`（`:772`），第一档给表示翻译（`:784`），整个 `aPS1` 交给 `TransferRelatedSRR`（`:828`）。落地于 `transfer_shape/product_definition.rs`。
- **`TransferEntity(NAUO)`**（`cxx:859-981`）：`aPS(theProgress, nullptr, 2)`（`:938`），第一档 `TransferEntity(PD, ..., aPS.Next())`（`:945`）。第二档属 SRR 回退臂（`:970`），端口无该臂（直接取 PD 共享的第一条即返回），故只消费第一档，注释写明。
- **`TransferEntity(ContextDependentShapeRepresentation)`**（`cxx:1271-1333`）：本身不开 scope，把 `theProgress` 原样交给 `TransferEntity(rep, ..., theProgress)`（`:1305`）。端口 `transfer_cdsr` 增形参后直传 `transfer_shape_representation`。
- **`TransferEntity(ShapeRepresentationRelationship)`**（`cxx:1337-1433`）：`aPS(theProgress, nullptr, 2)`（`:1366`），循环 `i <= 2 && aPS.More()`（`:1367`）；`aRange = aPS.Next()` 在 `nbrep` 过滤（`:1370`）**之前**取（`:1369`），故 `nb_rep = 1/2` 时也各消耗一档。落地于 `transfer_shape/representation.rs`。
- **`TransferRelatedSRR`**（`cxx:2679-2728`）：形参是 `Message_ProgressScope& thePS` 而非 range——循环条件 `aSubsIt.More() && thePS.More()`（`:2692`），每条关系 `thePS.Next()`（`:2705` 的 SRR、`:2712` 的 MDADR）。端口改为收 `&ProgressScope`（`more()` / `next_step()` 均为 `&self`）。
- **`TransferEntity(MechanicalDesignAndDraughtingRelationship)`**（`cxx:1507-1572`）：`aPS(theProgress, nullptr, 2)`（`:1526`），循环无 `More()` 判断，每轮先 `aRange = aPS.Next()`（`:1529`）再做空表示 `continue`（`:1534`）；`TransferEntity(aShapeRepr, ..., aRange)`（`:1549`）。落地于 `transfer_shape/brep_representation.rs`。
- **`TransferEntity(ConstructiveGeometryRepresentationRelationship)`**（`cxx:1437-1502`）：`.cxx` 无形参、无 scope，端口保持原样。
- **未移植（本批确认）**：
  - `OldWay` 的子件遍历 `PS(aPSRoot.Next(), "Sub", nbitem)`（`cxx:1719`）——端口 `old_way`（`transfer_shape/brep_representation.rs`）只做 `aPSRoot`（`:1663`）+ 一次 `Next()` 给 `Transferring(rep, aRange)`（`:1673-1675`），没有 `graph.Shareds(start)` 的 CDSR/SRR 遍历与 `nsh` 装配（`:1710-1768`）。该遍历本身未移植，故不建空 scope。
  - `TransferEntity(MappedItem)` 的 `aPS(aPSRoot.Next(), "Part", aSRRnum)`（`cxx:2069`）——所属 `InternalParameters.ReadRelationship` 分支（`:2061-2091`：`TransferRelatedSRR(...)`、`aCund.NbChildren()` 决定 binder）在端口 `transfer_mapped_item` 中不存在，故无挂接点。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`occt-exchange` 128/0；`step_obj_gates` 4/4。

### 2026-12-05 补记（P3-2 第六批）：`STEPControl_Controller::TransferWriteShape`

- **新增覆写**：`StepController::transfer_write_shape_with_progress`（`step/control/controller.rs`），逐条对应 `STEPControl_Controller.cxx:452-487`：
  - `modeshape < 0 || modeshape > 4 -> IFSelect_RetError`（`cxx:459-462`）；
  - `ActWrite->SetGroupMode(aModel->InternalParameters.WriteAssembly)`（`cxx:466-470`）；
  - `WriteNonmanifold` 时建 `ShapeUpgrade_RemoveLocations`、`SetRemoveLevel(TopAbs_COMPOUND)`、`Remove(aShape)`、`aShape = GetResult()`、`aModifedMap = GetModifiedShapesMap()`（`cxx:472-480`）；
  - 转调 `XSControl_Controller::TransferWriteShape(aShape, FP, model, modeshape, theProgress)`（`cxx:481-482`）；
  - `XSAlgo_ShapeProcessor::MergeShapeTransferInfo(FP, aModifedMap, handle<ShapeExtend_MsgRegistrator>())`（`cxx:483-486`）。
- **支撑改动**：
  - `XSControl_Controller::TransferWriteShape` 的形状入口抽成 `xs_control::controller::transfer_write_shape_via_actor`（`XSControl_Controller.cxx:335-354`），默认 trait 方法与 STEP 覆写共用，行为不变。
  - `ShapeUpgrade_RemoveLocations` 的内部 map 改为保留 `(original, rebuilt)` 对，新增 `modified_shapes()`（`ShapeUpgrade_RemoveLocations.hxx:57-61` 的 `GetModifiedShapesMap`）；`ShapeKey`（TShape + location）不变。
  - `merge_shape_transfer_info_fp` 拆出 `merge_shape_transfer_info_fp_pairs`（`XSAlgo_ShapeProcessor.cxx:218-...`），`ShapeProcessMap` 与 `RemoveLocations` 两条来源共用；顺带删掉该函数尾部无用的 `let _ = result_from_shape;`。
  - `ActorOfFinderProcess` 增 `set_group_mode` 默认空实现（对应 `cxx:466-470` 处对 `STEPControl_ActorWrite` 的 down-cast 调用），`ActorWrite` 覆写。
- **注**：`STEPControl_Writer::Transfer`（`STEPControl_Writer.cxx:156-157`）本身也设一次 group mode，`writer.rs` 的那行保留，与 `cxx:156` + `cxx:466` 两次设置一致。`write.step.nonmanifold` 默认 0，故默认路径与本批之前逐字节一致。
- **未移植（本批确认）**：`MergeShapeTransferInfo` 的 `ShapeExtend_MsgRegistrator` 部分（`XSAlgo_ShapeProcessor.cxx:192-196` 的 `addMessages`）——端口无 `MsgRegistrator` 的 shape→messages 容器，调用点传空实现。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`occt-exchange` 128/0；`step_obj_gates` 4/4（119.87s）；`boolean_mesh_exchange_gates` 7/7。

### 2026-12-05 补记（P3-1 第一批）：CAF 验证属性与产品元数据读写

`STEPConstruct_ValidationProps` 本体此前已移植（`step/construct/validation_props.rs`：`LoadProps` / `GetPropReal` / `GetPropPnt` / `FindTarget` / `AddProp` / `AddVolume` / `AddArea` / `AddCentroid`），本批补的是两侧调用点——原先都是 `UNPORTED` 空实现。

- **读侧 `STEPCAFControl_Reader::ReadValProps`**（`cxx:1810-2006`，实现在 `step_caf_control/reader/read_attrs.rs`）：
  - 只看 `PROPERTY_DEFINITION_REPRESENTATION`，且其 `PROPERTY_DEFINITION` 名按 `_`→空格归一后等于 `geometric validation property`（`STEPConstruct_ValidationProps.cxx:536-551` 的兼容写法）；名为空（`$`）不过滤，与 `!PD->Name().IsNull()` 一致。
  - 目标实体解析走 `cxx:1852-1895` 的 `ProductDefinitionShape` 支：先 `Sharings(PDS)` 找 NAUO/SHUO 实例标签，再找 `PRODUCT_DEFINITION` 标签，最后回落 PDS 自身绑定。
  - `ShapeAspect` 支（`cxx:1899-1975`）走 `Sharings(SA)` → `PROPERTY_DEFINITION` → `Sharings(PD)` → `SHAPE_DEFINITION_REPRESENTATION` → 表示项；端口用 `entity_labels`（`bind_labels.rs` 里 PDS/PD/表示项/`MANIFOLD_SOLID_BREP` 都已绑定）替代 `TransferBRep` 反查。
  - 每个表示项先 `GetPropReal`（仅 `MEASURE_REPRESENTATION_ITEM`，按 `AREA_MEASURE`/`VOLUME_MEASURE` 分派并乘单位系数 `cxx:687-761`），再 `GetPropPnt`（3 坐标 `CARTESIAN_POINT`，按表示上下文的 `LengthFactor` 缩放 `cxx:765-819`），分别写 `XCAFDoc_Area` / `Volume` / `Centroid`。
  - 无属性时返回 false（`cxx:1829-1834`）。
- **写侧 `STEPCAFControl_Writer::writeValProps`**（`cxx:2052-2072`）：属性 pass 只做标签扫描；实体走 `step_caf_control/writer/transfer.rs::append_validation_properties`，在 `build_step_text` 末尾追加文本。
  - `WritePropsForLabel`（`cxx:1993-2048`）：`!IsMulti || IsAssembly` 才写面积/体积，质心无条件写；compound/assembly 递归子标签。
  - 每个值按 `AddProp`（`STEPConstruct_ValidationProps.cxx:373-414`）生成五实体链 `PROPERTY_DEFINITION` / `REPRESENTATION` / `PROPERTY_DEFINITION_REPRESENTATION`，前缀 `AddArea`（`:469-501`）/`AddVolume`（`:434-465`）生成的 `MEASURE_REPRESENTATION_ITEM` + 毫米 `DERIVED_UNIT`（指数 2/3），或 `AddCentroid`（`:505-514`）的 `CARTESIAN_POINT('centre point',...)`。
  - **未移植**：`WriteSchema == 3`（AP203）时追加 `GEOMETRIC_VALIDATION_PROPERTIES_MIM` 的 subschema 标识（`AddProp` `cxx:403-411`）。端口 `step::format` 默认写 `AUTOMOTIVE_DESIGN`，该分支不可达。
- **读侧 `STEPCAFControl_Reader::ReadProductMetadata`**（`cxx:6905-6962`）：按 `PRODUCT_DEFINITION` → `PRODUCT_DEFINITION_FORMATION::OfProduct`（`getProductFromProductDefinition` `cxx:6620-6630`）→ `PRODUCT`，把 `ProductID` / `ProductName` / `Description` / `ProductDefinition` 写入标签的 `TDataStd_NamedData`（端口新增 `LabelData::named_data`）。
- **写侧 `STEPCAFControl_Writer::writeMetadata`**（`cxx:1777-1793`）：`writeMetadataForLabel`（`cxx:1796-1917`）按 `NamedData` 字符串逐条调用 `writeMetadataRepresentationItem`（`cxx:1920-1990`），端口由 `append_metadata_items` 追加 `PROPERTY_DEFINITION` / `GENERAL_PROPERTY` / `GENERAL_PROPERTY_ASSOCIATION` / `REPRESENTATION` / `PROPERTY_DEFINITION_REPRESENTATION` / `DESCRIPTIVE_REPRESENTATION_ITEM`。第二批已把 `named_data` 扩为字符串/整数/实数三容器，写侧三容器同序输出（`cxx:1845-1903`）。
- **仍未移植**：`ReadMetadata`（`cxx:6861-6900`）的 `collectPropertyDefinitions` / `collectRelatedPropertyDefinitions` / `fillAttributes` 三重图遍历（需要 `GENERAL_PROPERTY_ASSOCIATION` 反查与实数/整数容器）。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`cargo test -p occt-exchange --offline` 128/0。`data/` 与本仓测试集中没有带 `geometric validation property` 的 STEP，因此本批无既有基线可对拍；未新增测试。

### 2026-12-05 补记（P3-1 第二批）：`ReadMetadata`、外部引用读写、AP242 基准/几何公差写

承接第一批。本批把 P3-1 余下的三块补齐（维度写与标注平面仍缺，见下）。

- **`TDataStd_NamedData` 三容器**（`xcaf_doc/attrs/named_data.rs`）：`NamedData { strings, integers, reals }`。`TDataStd_NamedData.cxx:322-344` 的三个 `Set*` 各自独立只碰自己的 map，故三容器可同名并存；`LabelData::named_data` 由 `BTreeMap<String,String>` 改为该结构，`ReadProductMetadata` 与 `writeMetadata` 调用点同步改 `set_string` / `.strings`。
- **读侧 `ReadMetadata`**（`cxx:6861-6900`，`reader/read_attrs.rs::read_metadata`）：
  - `collectPropertyDefinitions`（`cxx:6635-6661`）：`GENERAL_PROPERTY` 的 `Sharings` 中取 `GENERAL_PROPERTY_ASSOCIATION`，再取第 3 参数 `PropertyDefinition`。
  - `collectRelatedPropertyDefinitions`（`cxx:6701-6725`）：属性自身 + `PROPERTY_DEFINITION_RELATIONSHIP` 的 `RelatedPropertyDefinition`（第 2 参数）。
  - `collectShapeLabels`（`cxx:6665-6696`）/ `collectBinders`（`cxx:6744-6857`）：`PD` / `PDS→Definition().ProductDefinition()` / `NAUO` / `SHUO` / `ShapeAspect`（`DRAUGHTING_MODEL_ITEM_ASSOCIATION` 提前 break、`ITEM_IDENTIFIED_REPRESENTATION_USAGE` 取 `IdentifiedItem`、`PropertyDefinition` → SDR → `findReprItems`、SDR 直取）。端口无 `TransientProcess` binder 表，改用 `entity_labels` 反查标签。
  - `fillAttributes`（`cxx:7000-7190`）：`Sharings(PD)` → `PROPERTY_DEFINITION_REPRESENTATION` → `UsedRepresentation::Items`，按三个 item 种类落容器——`DESCRIPTIVE_REPRESENTATION_ITEM` → `SetString`、`MEASURE_REPRESENTATION_ITEM` → `SetReal`（单位折算见下）、`VALUE_REPRESENTATION_ITEM` → 按 `Interface_ParamInteger` / `ParamReal` 落整数或实数。
  - 单位折算 `metadata_measure_scale`（`cxx:7067-7167`）：派生单元逐元素按 `Exponent`（长度单元 `VOLUME_MEASURE` 用 `pow(LengthFactor, exp)`，其余 `aParam /= pow(...)`，与 `cxx:7097-7105` 逐字一致，含 OCCT 该分支 `aParam =` 覆盖而非累乘的写法）；质量单元走 `GetMassConversionFactor`（`cxx:2369-2396`，`SI_UNIT` 名为 `GRAM` 时乘 SI 前缀）；其余走 `STEPConstruct_UnitContext` 的 `Area` / `Volume` / `Length` 因子。非派生单元同构（`cxx:7134-7167`）。
- **读侧外部引用**（`STEPCAFControl_Reader::Transfer` `cxx:584-740`，`reader/transfer.rs`）：
  - `collect_shape_pd_maps`（`cxx:586-639`）：`ShapePDMap` / `PDFileMap`。OCCT 用 `MapIndex` 遍历 `PRODUCT_DEFINITION` binder 并只保留形状在 `ShapesMap` 内的；端口改为按 `PRODUCT_DEFINITION → FORMATION → PRODUCT` 的 `ProductName` 匹配已转移形状键，`PDFileMap` 为每个 PD 先绑空 `ExternFile`（`cxx:622-623`）。
  - `load_extern_refs`（`cxx:650-740`）：`STEPConstruct_ExternRefs::LoadExternRefs` + 槽位门槛（格式为 `STEP AP203`/`STEP AP214`、文件名非空、`AbsolutePath` 与主文件不同、`ProductDefinition` 在本次转移内）→ `ReadExternFile`（`cxx:737-738`）；外层 `ProgressScope` 按 `NbExternRefs` 开（`cxx:654`）。
  - 未移植：`aRange` 未继续下传给子文件的 `Transfer`（`cxx:737` 传的是 `aRange`；端口 `read_extern_file` 内部走 `transfer_into` 的默认范围）。
- **写侧外部引用**（`STEPCAFControl_Writer::Write` `Writer.cxx:323-349`）：`transferExternFiles`（`cxx:892-920`）为每个零件生成该零件自己的 STEP 文本（OCCT 是每文件一套 reader/writer，此处用 `build_step_text(单标签, is_multi=true)` 等价产出）存 `CafWriter::extern_texts`；`Write` 的 extern 循环按 `anExtFile->GetWS()->SendAll`（`Writer.cxx:343`）逐份落盘并置 `write_status`。
- **写侧 AP242 基准/几何公差**（`writeDGTsAP242` `cxx:4912-5325`，实现在新增 `writer/write_dgts.rs`，由 `build_step_text` 在 `gdt_mode` 下追加）：
  - `writeShapeAspect`（`cxx:3058-3147`）：`SHAPE_ASPECT`（名字取标签名第一个空格之后，`cxx:3096-3112`）+ `GEOMETRIC_ITEM_SPECIFIC_USAGE(name, desc, #sa, #sdrRepr, (#item))`。
  - `writeDatumAP242` 简单基准（`cxx:3369-3417`、`:3560-3595`）：0/1/多参照形状分别落裸 `DATUM_FEATURE`、把 `SHAPE_ASPECT` 原位换成 `DATUM_FEATURE`、`(DATUM_FEATURE() COMPOUND_SHAPE_ASPECT(...))` + `SHAPE_ASPECT_RELATIONSHIP`；随后 `DATUM('','',#pds,.F.,'A')` 与 `SHAPE_ASPECT_RELATIONSHIP($,sa,datum)`；同名同靶去重（`cxx:4958-4977` 的 `aNameIdMap` / `aDatumMap`），无形状时回落 `myGDTCommonPDS`（`cxx:3325-3341`）。
  - `writeGeomTolerance`（`cxx:4281-4504`）：`LENGTH_MEASURE_WITH_UNIT` + 单/多参照形状（多者 `COMPOSITE_SHAPE_ASPECT` + 关系）+ 修饰符数组（`ALL_AROUND`/`ALL_OVER` 不算修饰符，`cxx:4361-4367`，枚举字面量按 `RWStepDimTol_RWGeometricToleranceWithModifiers.cxx:180-232`）+ `WriteDatumSystem`（`cxx:3952-4178`：按 `DatumObject::GetPosition()` 分组 `DATUM_REFERENCE_COMPARTMENT`，同位置多基准用 `COMMON_DATUM`，最后统一包一层 `DATUM_SYSTEM`）。子类型选择按 `GetGeomTolerance`（`cxx:1312-1333`）+ `cxx:4425-4491` 的四条组合臂，写出的复杂实例与 `RWGeoTolAndGeoTolWthDatRef.cxx:158-200` / `RWGeoTolAndGeoTolWthMod.cxx:250-260` 逐字段一致。
  - **未移植（本批确认）**：`writeDIM`（`cxx:5020-5252`）与 `WriteDimValues`（`cxx:3601-3930`）——缺 `DimensionData` 上的 `XCAFDimTolObjects_DimensionObject` 修饰符/小数位/路径几何；`writeToleranceZone`（`cxx:4221-4275`）——门槛 `GetTypeOfValue()` / `GetZoneModifier()` 在 `GeomToleranceData` 上未建模；基准靶（非简单基准，`cxx:3419-3558`）——需 `GeomToStep_MakeAxis2Placement3d` 与 `SHAPE_REPRESENTATION_WITH_PARAMETERS`；`writePresentation`（`cxx:3151-3260`）——需 `DRAUGHTING_MODEL` / `ANNOTATION_PLANE` / `DraughtingCallout`。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors（含 `--all-targets`）；`cargo test -p occt-exchange --offline` 128/0。本仓 `data/` 与测试集无带外部引用或 AP242 GDT 的 STEP，故这三块仍无既有基线可对拍；未新增测试。
### 2026-12-05 补记（P3-1 第三批）：维度写 `writeDIM` / `WriteDimValues`、公差等级 `LIMITS_AND_FITS`、维度读侧类型/小数位/角向限定符

承接第二批。本批补齐 P3-1b 里工作量最大的一块：维度写整链，并把读侧的 `DimensionData` 从「只有 values + 描述」扩到 `XCAFDimTolObjects_DimensionObject` 的实际字段。

- **枚举对齐**（`step_caf_control/gdt_property/enums.rs`）：`DimensionType` 由「CommonLabel 在 1」改回 OCCT 枚举顺序（`Location_None`=0 … `DimensionPresentation`=31），并补 `LocationAngular` / `LocationOriented` / `LocationWithPath` / `SizeAngular` / `SizeWithPath` / `DimensionPresentation`；新增 `AngularQualifier` 与两组判别值模块 `dimension_qualifier_code` / `angular_qualifier_code`（`XCAFDimTolObjects_DimensionQualifier` = None/Min/Max/Avg = 0/1/2/3，`AngularQualifier` = None/Small/Large/Equal = 0/1/2/3）。`dim_names.rs` 补 `is_dimensional_location` / `is_dimensional_size`（逐字照 `XCAFDimTolObjects_DimensionObject.cxx`）与 `dimension_type_from_code`。
- **`DimensionData` 扩字段**（`xcaf_doc/attrs/dim_tol.rs`）：`qualifier` / `angular_qualifier` / `decimal_places` / `modifiers` / `tolerance_class` / `direction` / `descriptions`，`values` 的语义写死为 `myVal`（长度 1 = 只有公称、2 = 范围、3 = 正负公差），与 `IsDimWithRange()` / `IsDimWithPlusMinusTolerance()` 完全等价。`LabelData` 新增 `dim_tol_first_refs` / `dim_tol_second_refs`，`link_shape_to_dgt` 按 `DIMENSION_REF_FIRST_GUID` / `DIMENSION_REF_SECOND_GUID` 分开记，供 `GetRefShapeLabel(L, first, second)`（`XCAFDoc_DimTolTool.cxx:480-534`）分槽；`DimTolRefGUID` 单靶情形回落第一个槽（`cxx:530-532`）。
- **写侧 `writeDIM`**（`cxx:5010-5252`，`writer/write_dgts.rs::write_dimension`）：
  - 参照形状按 `GetRefShapeLabel` 两槽取，各自走 `writeShapeAspect`；多靶时 `COMPOSITE_SHAPE_ASPECT('','',#pds,.T.)` + 每靶一条 `SHAPE_ASPECT_RELATIONSHIP('',.F.,'',#csa,#sa)`（`cxx:5058-5128`）。
  - 特性实体按 `IsDimensionalLocation` / `Location_Angular` / `IsDimensionalSize` / `Size_Angular` 分派，写 `DIMENSIONAL_LOCATION(name,$,sa1,sa2)`、`ANGULAR_LOCATION('',$,sa1,sa2,relator)`、`DIMENSIONAL_SIZE(sa1,name)`、`ANGULAR_SIZE(sa1,'',relator)`；属性个数与顺序照 `RWStepShape_RWDimensionalLocation.cxx` / `RWStepShape_RWAngularLocation.cxx` / `RWStepShape_RWDimensionalSize.cxx` / `RWStepShape_RWAngularSize.cxx` 的 WriteStep（`shape_aspect_relationship` 只有 4 个属性，描述为空写 `$`）。
- **写侧 `WriteDimValues`**（`cxx:3601-3858`）：公称值（`GetValue()`：长度 1/3 取 `Value(1)`，长度 2 取 `Value(1)`/`Value(2)` 中点）；`HasQualifier() && !isAngle` → `TYPE_QUALIFIER('minimum'|'maximum'|'average')`，`NbOfDecimalPlaces > 0` → `VALUE_FORMAT_TYPE_QUALIFIER('NR2 L.R')`，两者合成 `QUALIFIED_REPRESENTATION_ITEM((...))` 挂到公称项；范围取 `GetLowerBound()`/`GetUpperBound()` 两条 `lower limit` / `upper limit`；修饰符合成 `COMPOUND_REPRESENTATION_ITEM(item_element_values)`；`Location_Oriented` 加 `AXIS2_PLACEMENT_3D('orientation',#loc,.T.,#axis,.F.,$)`；描述项 `DESCRIPTIVE_REPRESENTATION_ITEM(name,value)`；末了 `SHAPE_DIMENSION_REPRESENTATION('',(...),#context)` + `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#dim,#sdr)`；正负公差 `MEASURE_WITH_UNIT(*_MEASURE(v),#unit)` → `TOLERANCE_VALUE(lower,upper)` → `PLUS_MINUS_TOLERANCE(#tv,#dim)`；公差等级 `LIMITS_AND_FITS(form,zone,grade,'')` → `PLUS_MINUS_TOLERANCE(#laf,#dim)`。
  - `CreateDimValue`（`cxx:2998-3053`）：返回的是**复杂实例**，值与单位内联在 `MEASURE_WITH_UNIT(v,#unit)` 组件里（`RWStepRepr_RWReprItemAndLengthMeasureWithUnit.cxx` 等四支的 WriteStep 组件顺序：长度支 `(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT(...) [QUALIFIED_REPRESENTATION_ITEM((...))] REPRESENTATION_ITEM('name'))`，角向支把 `LENGTH_MEASURE_WITH_UNIT()` 换成 `PLANE_ANGLE_MEASURE_WITH_UNIT()`）。
  - 角向单位 `ensure_plane_angle_unit`：按 `GetUnit(rc, true)` 在表示上下文的单元表里找 `PLANE_ANGLE_UNIT` 组件，找不到才补一条 `(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))`，按上下文 id 缓存。
- **公差等级字母表**（新增 `gdt_property/tolerance_class.rs`）：`get_dim_class_of_tolerance`（`STEPCAFControl_GDTProperty.cxx:448-674`）两趟比较——第一趟大小写不敏感、第二趟大小写敏感，第二趟全不中即判 `hole`（`cxx:665-668`）；候选串顺序逐条照抄（含 `"b"` 在 `"y"` 之后重复出现一次）。`get_limits_and_fits`（`cxx:1076-1196`）反向：`IT01` → `"01"`，其余 `(int)grade + 1`；hole 用大写字母、shaft 用小写。
- **读侧补齐**（`reader/gdt/set_dim.rs`）：
  - `collect_dim_object_input` 原先拿实体类型名当 `GetDimType` 的输入，改成取 `DIMENSIONAL_SIZE` 第 2 参数 / 其余第 1 参数的 `name` 属性（`cxx:4844-4852`）。
  - `classify_dimension_entity`（`cxx:4855-4922`）：`GetDimType` 认不出名字时按具体子类型判 `Size_Angular` / `Location_Angular`（并读 `ANGLE_RELATOR` 参数，`ANGULAR_SIZE` 第 3 参数、`ANGULAR_LOCATION` 第 6 参数）与 `Size_WithPath` / `Location_WithPath`。
  - `VALUE_FORMAT_TYPE_QUALIFIER('NR2 L.R')` -> `parse_decimal_places`（`cxx:4813-4822`）；`TYPE_QUALIFIER` 的 name 进 `qualifier_name`。
  - `PLUS_MINUS_TOLERANCE` 的 `ToleranceMethodDefinition` 选中的 `LIMITS_AND_FITS` -> `read_limits_and_fits`（只认 `LIMITS_AND_FITS` 类型，等价 `aTMD.CaseNumber() == 2`）。
- **仍未移植（本批确认）**：`DimensionType_CommonLabel` / `DimensionPresentation` 的纯标注分支（`cxx:5024-5041`、`:5131-5143`，都只调 `writePresentation`，需 `DRAUGHTING_MODEL` / `ANNOTATION_PLANE`）；`WriteDerivedGeometry`（`cxx:3861-3945`）需 `GetPoint()` / `GetPoint2()` 与 `CONSTRUCTIVE_GEOMETRY_REPRESENTATION`，读侧从不填 `DimensionData::points`；`Location_WithPath` / `Size_WithPath`（`cxx:5192-5201`、`:5230-5239`）需 `GetPath()` 的 `TopoDS_Edge` 转 `SHAPE_ASPECT`，端口没有可用标签解析 PDS/表示对；`writeToleranceZone`（`cxx:4221-4275`）与基准靶、`writePresentation` 同上批。
- **门禁**：`cargo check -p occt-exchange --offline --all-targets` 0 errors；`cargo test -p occt-exchange --offline` 128/0；`cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test step_obj_gates -- --nocapture` 4/4（148.29s）。本仓 `data/` 无 `DIMENSIONAL_SIZE` / `DIMENSIONAL_LOCATION` / `GEOMETRIC_TOLERANCE` 的 STEP，本批仍无既有基线可对拍；未新增测试。

### 2026-12-05 补记（P3-1 第四批）：公差带 `writeToleranceZone`、基准靶 `PLACED_DATUM_TARGET_FEATURE`、`*_WITH_PATH` 维度、`orientation` 方向读侧

承接第三批。本批把 P3-1b 剩余的四块里可落地三块补齐（`writePresentation` 仍缺，理由见下）。

- **公差带写 `writeToleranceZone`**（`cxx:4221-4275`，`writer/write_dgts.rs::write_tolerance_zone`）：
  - 门槛 `GetTypeOfValue() != None || GetZoneModifier() == Runout`（`cxx:4233-4238`）。`GeomToleranceData` 新增 `type_of_value` / `zone_modifier` / `value_of_zone_modifier` 三字段。
  - `TOLERANCE_ZONE_FORM(GetTolValueType(type_of_value))`：`GetTolValueType` 的 `default` 臂返回 `"unknown"` 而非空串（`cxx:1527-1528`），本批一并改正 `get_tol_value_type_name`。
  - `TOLERANCE_ZONE('','',#of_shape,.F.,(#tol),#form)`（`RWStepDimTol_RWToleranceZone.cxx` 字段序：name、description、of_shape、product_definitional、defining_tolerance、form）。
  - runout 链 `PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(v),#unit)` → `RUNOUT_ZONE_ORIENTATION(#pamwu)` → `RUNOUT_ZONE_DEFINITION(#zone,(),)`。末者只写两个属性，因为 `RWStepDimTol_RWRunoutZoneDefinition.cxx::WriteStep` 不写继承来的 `orientation`——端口照抄该控制流，不补第三个参数。
  - 读侧（`reader/gdt/set_geom.rs`）原先用「名字里含 diameter/cylindrical」猜类型，本批改为 OCCT 的精确分支：`GetTolValueType(aForm->Name())` 大小写不敏感等值比较，`ProjectedZoneDefinition.ProjectionLength` → `zone_modifier = Projected`，`RunoutZoneDefinition.Orientation.Angle` → `zone_modifier = Runout`（`cxx:5159-5219`）。`ToleranceZoneDefinition` 补 `projection_length`（`PROJECTED_ZONE_DEFINITION` 第 4 参数）。
- **基准靶写 `writeDatumAP242` 非简单臂**（`cxx:3419-3558`，`writer/write_dgts.rs::write_datum_ap242`）：
  - 分支条件 `isSimpleDatum = !IsDatumTarget()`，且 `DatumTargetType_Area` 无靶形状时降级为简单基准（`cxx:3352-3366`）。端口不携带基准靶拓扑，`Area` 恒走简单臂。
  - 非简单臂：`PLACED_DATUM_TARGET_FEATURE('', <target name>, #pds, .T., <target id>)`；`HasDatumTargetParams()`（= 长度/宽度/轴向任一已设，`XCAFDimTolObjects_DatumObject.cxx` 的 `SetDatumTarget*` 均置 `myIsValidDT`）时追加 `PROPERTY_DEFINITION('',$,(#pdtf))` + `SHAPE_REPRESENTATION_WITH_PARAMETERS('',(items),#rc)` + `SHAPE_DEFINITION_REPRESENTATION(#pd,#srwp)`，items 顺序照 OCCT：值项在前（`Point` 无值项、`Line`/`Circle` 各一项、`Rectangle` 两项 `target length`/`target width`，均 `POSITIVE_LENGTH_MEASURE`），`orientation` 的 `AXIS2_PLACEMENT_3D` 在末位；随后 `FEATURE_FOR_DATUM_TARGET_RELATIONSHIP` 挂到单靶 `Shape_Aspect` 或多靶 `COMPOSITE_SHAPE_ASPECT`。
  - `theIsFirstDTarget` 语义补齐：第二轮的同名基准靶不再被整条跳过，而是复用已写 `DATUM` 并只加关系（`cxx:3560-3581`、`:4976-4977`）。`DatumData` 补 `datum_target_type`（OCCT 判别值 `Point`=0/`Line`=1/`Rectangle`=2/`Circle`=3/`Area`=4，与本 crate 枚举声明顺序不同，故显式映射）。
- **`Location_WithPath` / `Size_WithPath`**（`cxx:5192-5201`、`:5230-5239`）：
  - 写侧 `DIMENSIONAL_LOCATION_WITH_PATH('',$,sa1,sa2,#path)` / `DIMENSIONAL_SIZE_WITH_PATH(sa1,name,#path)`（`RWStepShape_RWDimensionalLocationWithPath.cxx` 4 属性、`RWStepShape_RWDimensionalSizeWithPath.cxx` 3 属性）。`DimensionData` 补 `path`（端口存标签）。
  - 读侧 `resolve_dimension_path`：`Sharings(pathSA)` → `GEOMETRIC_ITEM_SPECIFIC_USAGE` → `IdentifiedItem(1)` → `Sharings` 取 `REPRESENTATION_ITEM` → `getShapeLabel`（`cxx:4923-4963`）；解析失败时整条维度不落属性，与 OCCT 直接 `return` 等价。
- **`orientation` 方向读侧 + `AXIS2_PLACEMENT_3D` 参数修正**：
  - 读侧补 `cxx:4966-4981`：`AXIS2_PLACEMENT_3D` 名为 `orientation`、`Axis` 与 `RefDirection` 均非空时，取 `RefDirection.DirectionRatios`（3 项取全、2 项补 z=0）为 `SetDirection`。`collect_repr_items` 识别 `AXIS2_PLACEMENT_3D` 时记下实体（`cxx:4667-4668`）。
  - **修正既有缺陷**：`WriteDimValues` 的 `Location_Oriented` 分支原先写 `AXIS2_PLACEMENT_3D('orientation',#loc,.T.,#axis,.F.,$)`（6 个参数，非法）。按 `RWStepGeom_RWAxis2Placement3d.cxx::WriteStep`（name、location、axis、ref_direction）与 `cxx:3773-3775` 的 `Init(..., hasAxis=true, hasRefDirection=false, null)` 改为 `AXIS2_PLACEMENT_3D('orientation',#loc,#axis,$)`。注意 OCCT 自身把方向写在 `Axis`、读侧却读 `RefDirection`，故 OCCT 自产文件读回时方向丢失；端口逐字照抄两侧控制流，未做「补齐」。
- **仍未移植（本批确认）**：`writePresentation`（`cxx:3151-3260`）——首门槛 `thePresentation.IsNull()`，端口从不物化 `XCAFDimTolObjects_*Object::GetPresentation()`（被标注对象的曲面细分拓扑），故该函数每次调用都会在门槛处返回；其标注平面臂还需 `DRAUGHTING_MODEL` / `ANNOTATION_PLANE` / `DraughtingCallout`，`DimensionType_CommonLabel` / `DimensionPresentation` 两个纯标注臂同样只调它。`WriteDerivedGeometry`（`cxx:3861-3945`）当时未移植——需读侧 `readConnectionPoints`（`cxx:2954-3086`）先填 `GetPoint()` / `GetPoint2()`，写侧还需 `aCGRepr` / `aCGReprRel` / `dummyRC` / `dummyGISU` 四个由 `writeShapeAspect` 侧信道带出的句柄（`cxx:3000-3002`、`:5257-5271`）。（第五批已补，见下。）
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`cargo test -p occt-exchange --offline` 128/0。本仓 `data/` 与测试集无 `TOLERANCE_ZONE` / `PLACED_DATUM_TARGET_FEATURE` / `*_WITH_PATH` 的 STEP，仍无既有基线可对拍；未新增测试。

### 2026-12-05 补记（P3-1 第五批）：`WriteDerivedGeometry` / `readConnectionPoints` 连接点、`write_dgts` 模块分拆

承接第四批。本批把 P3-1b 最后一块非标注类缺口补齐，P3-1 只剩 `writePresentation`。

- **写侧 `WriteDerivedGeometry`**（`cxx:3861-3945`，`writer/write_dgts/dimension.rs::write_derived_geometry`）：
  - 门槛 `GetPoint()` 非空（或定位类的 `GetPoint2()`）。首点：`CARTESIAN_POINT('',(x,y,z))` + `DERIVED_SHAPE_ASPECT('','',#of_shape,.F.)` + `GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#dsa,#repr,(#pnt))` + `SHAPE_ASPECT_DERIVING_RELATIONSHIP('','',#dsa,#firstSA)`，随后**把 `theFirstSA` 换成该 DSA**，后续特性实体用的是替换后的靶（`cxx:3881-3909`）。
  - 次点（仅定位类）：同样的三点式，但 `SHAPE_ASPECT_DERIVING_RELATIONSHIP` 的第二端是 `theSecondSA`，为空时写 `$`（`cxx:3911-3944`）。
  - 两点都登记进 `aConnectionPnts`（`cxx:3000-3002` 的 `dummyRC` / `dummyGISU` 侧信道在端口里落成 `dummy_repr` 与 `connection_points` 两个 `&mut` 参数）。
- **`CONSTRUCTIVE_GEOMETRY_REPRESENTATION` 收尾**（`cxx:5256-5271`，`writer/write_dgts/mod.rs::append_dgt_ap242`）：全部维度写完后，若 `aConnectionPnts` 非空则写一条 `CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(点列表),#rc)`（`rc` 取 `dummyRC` 的上下文字段），再写 `CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#dummyGISU->UsedRepresentation(),#cgRepr)`。注意它是整段共享一条，不是每个维度一条。
- **读侧 `readConnectionPoints`**（`cxx:2954-3086`，`reader/gdt/set_dim.rs::read_connection_points`）：
  - `DIMENSIONAL_SIZE` 走 `AppliesTo()`，`DIMENSIONAL_LOCATION` 走 `RelatingShapeAspect()` / `RelatedShapeAspect()`；对每个 shape aspect 取 `DERIVED_SHAPE_ASPECT` 的 `DERIVING_RELATIONSHIP`，再沿 `GEOMETRIC_ITEM_SPECIFIC_USAGE` 的 identified item 判类型：`CARTESIAN_POINT` → `SetPoint` / `SetPoint2`，`AXIS2_PLACEMENT_3D` → `SetConnectionPointAxis`（`cxx:3020-3084`）。
  - 两个槽位按 OCCT 的顺序分配（第一个满足的点进 `Point`，第二个进 `Point2`），连接名取 shape aspect 的 `name`。
- **`write_dgts` 分拆**（`writer/write_dgts.rs` 1766 行 → `writer/write_dgts/`）：
  - `mod.rs`（`append_dgt_ap242` + `primary_target`）、`gdt_common.rs`（OCCT 枚举名字表、单位查找、`DatumAttr`/`GeomTolAttr`/`DimensionAttr` 取属性）、`shape_aspect.rs`（`writeShapeAspect` / `replace_with_datum_feature` / `compose_shape_aspects` / `shape_l_pds`）、`datum.rs`（`writeDatumAP242` 全臂 + 基准靶参数 + `write_axis2_placement`）、`tolerance.rs`（`writeGeomTolerance` + `writeToleranceZone` + `WriteDatumSystem`）、`dimension.rs`（`writeDIM` + `WriteDimValues` + `WriteDerivedGeometry` + `CreateDimValue`）。纯搬移，未改控制流；调用方仍是 `writer::write_dgts::append_dgt_ap242`。
  - 同批修正两处：`RUNOUT_ZONE_DEFINITION(#zone,(),)` 去掉多余尾逗号（`RWStepDimTol_RWRunoutZoneDefinition.cxx` 只有 `zone, boundaries` 两个属性）；`write_dgts` 文件头与 `write_dimension` 文档里「`WriteDerivedGeometry` 未移植」的过时说明删掉。
- **仍未移植（P3-1 仅剩）**：`writePresentation`（`cxx:3151-3260`）——首门槛 `thePresentation.IsNull()`，端口从不物化 `XCAFDimTolObjects_*Object::GetPresentation()`（被标注对象的曲面细分拓扑），故该函数每次调用都会在门槛处返回；其标注平面臂还需 `DRAUGHTING_MODEL` / `ANNOTATION_PLANE` / `DraughtingCallout`，`DimensionType_CommonLabel` / `DimensionPresentation` 两个纯标注臂同样只调它。
- **门禁**：`cargo check -p occt-exchange --offline --all-targets` 0 errors、无新增 warning；`cargo test -p occt-exchange --offline` 128/0。本仓 `data/` 与测试集无带连接点的 AP242 标注 STEP，仍无既有基线可对拍；未新增测试。`write_dgts` 各子模块 89–583 行，均低于 1000 行。`writer/transfer.rs`（1122 行）仍超 1000 行，未在本批分拆。

### 2026-12-05 补记（重构）：`writer/transfer.rs` 分拆

`writer/transfer.rs`（1187 行）超 1000 行，按职责拆成 `writer/transfer/` 六个文件，纯搬移、未改控制流与函数体：

- `mod.rs`（333 行）：`StepModelType`、`Transfer` 四个入口（`transfer_document` / `transfer_document_mode` / `transfer_label` / `transfer_labels` / `transfer_labels_with_progress`）、`prepareUnit`、`transferExternFiles`、`shape_key`、`Write` / `WriteStream` / `Perform`。对外仍是 `writer::transfer::StepModelType`，`writer/mod.rs` 的 `mod transfer;` 与 `pub use transfer::StepModelType;` 未变。
- `step_text.rs`（156 行）：`build_step_text`（模型/装配两条序列化路径 + 属性 pass 顺序）与 `build_step_assembly`。
- `styles.rs`：`append_shuo_entities`、`append_assembly_subshape_styles`、`append_assembly_shape_attrs(doc, labels, item_ids, step)`、`append_visual_material_styles(doc, labels, item_ids, step)`、`append_visual_material_occurrences(doc, occurrences, item_ids, step)`。
- `props.rs`（285 行）：`append_material_properties`、`append_validation_properties`、`emit_val_props_for_label`、`ValPropEmitter`、`label_shape_target`、`label_shape_aspect_target`。
- `metadata.rs`（114 行）：`append_metadata_items`、`emit_metadata_for_label`、`emit_metadata_chain`。
- `literals.rs`（26 行）：`insert_step_data`、`step_num`、`step_ref`、`step_string`、`step_quote`。

跨模块可见性：`step_quote` 与 `label_shape_aspect_target` 在 `transfer/mod.rs` 以 `pub(super) use` 重新导出，`write_dgts` 里既有的 `super::transfer::label_shape_aspect_target` / `super::super::transfer::step_quote` / `crate::step_caf_control::writer::transfer::step_quote` 三条路径全部保持有效。

- **门禁**：`cargo check -p occt-exchange --offline --all-targets` 0 errors；本批未新增 warning（`transfer/mod.rs:65` 的 `let mut s_tool` 为原有代码，`git show HEAD` 对照确认拆前即存在）；`cargo test -p occt-exchange --offline` 128/0。未改几何、未新增测试，`occt-topo` 未改动，`step_obj_gates` 不重复跑。

同批（分拆后紧随的一步）：`step_text.rs` 里两条序列化臂重复的属性 pass 收敛到两个方法。

- `CafWriter::append_visual_materials(doc, labels, item_ids, occurrences, step)`：`vis_mat_mode` 关闭时原样返回；开启时先跑产品级 `append_visual_material_styles`，`occurrences` 为 `Some`（装配臂）再跑 `append_visual_material_occurrences`，为 `None`（扁平模型臂，没有 occurrence）只跑前者。原先是装配臂内联两趟、扁平臂内联一趟。`item_ids` 是该次写出登记的形状 → `RepresentationItem` 表，两个 appender 据此把样式挂到实体项（见下文旁支修复）。
- `CafWriter::append_attribute_entities(doc, labels, is_multi, step)`：`writeDGTsAP242`（`cxx:4912-5325`，受 `gdt_mode` 门控）→ `writeMaterials`（`cxx:5365-`）→ `writeValProps`（`cxx:2052-2072`）→ `writeMetadata`（`cxx:1777-1793`）。原先这个四段链在两条臂里各写一遍（且各嵌套三层），现在只有一处。
- 后三者保持无 mode 门控——端口把实体产出推迟到这里，OCCT 是在各 `write*` 内部判断有无内容，各 appender 无内容时原样返回文本，故维持不变；本次只做去重，未新增/删除门控。
- **门禁**：`cargo check -p occt-exchange --offline` 0 errors；`cargo test -p occt-exchange --offline` 128/0。行为等价（两条臂的 append 顺序逐项对上原实现）。

### 2026-12-05 补记（缺陷修复）：`append_dgt_ap242` 返回值丢掉整段 STEP 文本

`write_dgts::append_dgt_ap242` 是「只产实体块」的 appender（`output` 只含新写的 DGT 实体），而 `step_text::append_attribute_entities` 把它当作「返回整段文本」的 appender 直接赋值给 `with_dgts`：

```text
let with_dgts = if self.gdt_mode { append_dgt_ap242(doc, step) } else { step.to_string() };
```

`gdt_mode` 默认开，且没有 DGT 的文件会在 `append_dgt_ap242` 开头 `return String::new()`，于是 `CafWriter` 对所有不带 PMI 的 STEP 输出空文本（`transfer_document` 仍返回 `true`，`step_text` 为 `Some("")`）。实测 `data/occ/ATU01038.step` / `bottom.step` / `top.step` / `a3n00.stp` 四个文件 `CafWriter` 输出长度均为 0，而同一模型直接走 `write_step_model_with_colors` 正常。

修复：`insert_step_data(step, &append_dgt_ap242(doc, step))`，与其他 appender 的「无内容则原样返回」契约一致。

**门禁**：`cargo check -p occt-exchange --offline --all-targets` 0 errors；`cargo test -p occt-exchange --offline` 128/0。`data/occ/ATU01038.step` 读入再写出长度 2,053,714 字符（修复前 0）。

### 2026-12-05 补记（缺陷修复）：预 heal 丢子形状颜色、样式实体不合 schema

用户问「解析 STEP 另写为 STEP 时原文件的材质/颜色是否带过去」，实测 `data/occ/ATU01038.step`（1 个自由 `Solid` 标签 + 385 个带 `ColorSurf` 的 `Face` 子标签）发现两处写侧缺陷。

**一、预 heal 后的子形状键对不上。** `write_api::write_step_model_with_subshape_colors` 先 `write_preheal(&ms.shape)`（默认 `SplitCommonVertex` + `DirectFaces`）再 `write_shape_named`，`WriteCtx::shape_item_ids` 的键因此属于 heal 后的新 TShape，而 `build_step_text` 收集的 `subshape_styles` 来自文档标签里的原始子形状，`shape_map_key` 对不上 → 被 heal 改写的面静默丢色（该文件 3 个面）。OCCT 侧对应控制流是 `ActorWrite.cxx:1465` 的 `aShapeProcessor.MergeTransferInfo(FP)`（`XSAlgo_ShapeProcessor.cxx:218-299`）：把每个原始子形状的 finder-process mapper 绑到 heal 后子形状的 binder，`STEPConstruct::FindEntity(FP, Shape)`（`STEPConstruct.cxx:12-25`）因此仍能解到写出的 `RepresentationItem`。

修复：`write_context::api::write_preheal_with_map` 在原有逐 op 管线（不改几何产出）之外把每个 op 的 `ShapeProcess_ShapeContext::Map()` 串成「原始 → 最终」链；`WriteCtx::merge_shape_process_map`（`context/emit_topology.rs`）按名表复刻 `MergeShapeTransferInfo` 的三种归宿（替换体自身、原形状被拆分时唯一存活子形状、否则不绑），把原键指向同一实体 id。

**二、`STYLED_ITEM` 的 styles 缺少 `PRESENTATION_STYLE_ASSIGNMENT` 包装、`SURFACE_STYLE_FILL_AREA` 多写一个空 name。** 读侧 `STEPConstruct_Styles::GetColors`（`cxx:735-770`，本仓 `construct_styles::colors`）只认 `PRESENTATION_STYLE_ASSIGNMENT` / `PRESENTATION_STYLE_BY_CONTEXT` 选择；直接挂 `SURFACE_STYLE_USAGE` 会被跳过，等于没颜色。另外 `StepVisual_SurfaceStyleFillArea` 只有一个属性（`ATU01038.step#30605:SURFACE_STYLE_FILL_AREA(#30606)`），原先写成 `SURFACE_STYLE_FILL_AREA('',#fill)` 使 `args[0]` 成为空 name，`ProcessAsSurfaceStyleFillArea`（`cxx:150-161`）取不到填充色。

修复：新增 `write_context/context/emit_styles.rs`（`WriteCtx::emit_surface_styled_item` / `emit_curve_styled_item`）与 `construct::styles_write::push_surface_styled_item` / `push_curve_styled_item`，按 `MakeColorPSA`（`cxx:597-711`）+ `AddStyle`（`cxx:290-321`）产出 `COLOUR_RGB → FILL_AREA_STYLE_COLOUR → FILL_AREA_STYLE → SURFACE_STYLE_FILL_AREA(#…) → SURFACE_SIDE_STYLE → SURFACE_STYLE_USAGE(.BOTH.,…) → PRESENTATION_STYLE_ASSIGNMENT → STYLED_ITEM('color',…)`；全部写作色入口（`write_step_with_color` / `write_step_with_name_and_color` / `write_step_with_options` / `write_step_model_with_colors` / `write_step_model_with_subshape_colors` / CAF `append_assembly_shape_attrs`）统一走这套；`append_visual_material_styles` / `append_visual_material_occurrences` 的两条内联链路同步补上 `PRESENTATION_STYLE_ASSIGNMENT` 包装与 `SURFACE_STYLE_FILL_AREA` 单参数写法。

**三、Compound 根标签的颜色挂到了 `SHAPE_REPRESENTATION` 上。** `WriteCtx::style_target_item` 只查 `shape_item_ids` 的直接命中，命中失败就退回 `rep`。`data/occ/a3n00.stp` 的模型形状是 `Compound`（3891 个节点，内含 `MANIFOLD_SOLID_BREP`），`emit_top` 只为子实体登记实体 id，Compound 自己不产生 `RepresentationItem`，于是根颜色落在 `ADVANCED_BREP_SHAPE_REPRESENTATION` 上——正是上文「根样式」那条路径，回读 `LoadStyles` 后无叶样式即被整包丢弃（修复前实测写出 1 个 `STYLED_ITEM` 指 `AB_S_R`，回读 `style_settings=0`）。

修复：`style_target_item` → `style_target_items`（`context/emit_topology.rs`），按 `MakeSTEPStyles`（`STEPCAFControl_Writer.cxx:1350-1460`）的递归语义展开：有自身实体的形状返回该实体；`Compound` / `CompSolid` 递归到子形状逐个返回；都没有时调用方才退回 `rep`（OCCT 对无几何的表示同样写根样式）。`write_step_model_with_colors` / `write_step_model_with_subshape_colors` / `write_step_model_with_options` / `write_step_with_color` / `write_step_with_name_and_color` / `write_step_with_options` 逐个目标发一条 `STYLED_ITEM`。

**对拍（`data/occ/ATU01038.step` 读入 → `CafWriter` 写出 → 再读入）**：源文件 386 个样式设置（1 Solid + 385 Face），修复前写出 383 个 `STYLED_ITEM`、回读 0 个样式；修复后写出 386 个 `STYLED_ITEM` / 386 个 `COLOUR_RGB`，回读 386 个样式设置，与源文件一致，根颜色也在。写出几何实体数不变（`ADVANCED_FACE` 386、`EDGE_CURVE` 952、`VERTEX_POINT` 583）。

**对拍（`data/occ/a3n00.stp` 读入 → `CafWriter` 写出 → 再读入）**：修复前写出 1 条指 `AB_S_R` 的根样式、回读 0；修复后写出 2 条指 `MANIFOLD_SOLID_BREP` 的样式，回读 2 条 `style_settings`（两处 `ColorSurf` 标签，色值 0.752941 与源一致）。

**门禁**：`cargo check -p occt-exchange --offline --all-targets` 0 errors；`cargo test -p occt-exchange --offline` 128/0；`actor_writectx_box_parity` / `actor_writectx_assembly_parity` / `assembly_placement_parity` PASS（`actor_writectx_elementary_parity` 的 `FAIL bad=5`、`assembly_scaffold_parity` 的 `SI_UNIT missing=1` 在本次改动前后一致，为既有失败，与颜色链无关）。

**旁支（已修）**：`step/control/actor_write/transfer_shape.rs` 的 `ActorWrite::Transfer` 现在按 `ActorWrite.cxx:1446` 在每个子形状 `bind_sub_item` 之后调用 `shape_processor.merge_transfer_info_fp(fp)`，把 `ShapeProcessMap` 里的「原始子形状 → 愈合后替换形状」重绑到刚绑定的 `RepresentationItem` 上（`XSAlgo_ShapeProcessor.cxx:218-299`）。这是 `STEPConstruct::FindEntity(FP, Shape)`（`STEPConstruct.cxx:12-25`）能反查到文档自身子形状的前提；空映射时为空操作。

**旁支（原判断有误，已复核）**：`data/occ/a3n00.stp` 读入后根 `Compound` 下的两个 `Solid` **不是重复几何**。实测子形状为 `Solid 219 面` + `Solid 7 面`，面 id 互不相同（`unique_faces=226 duplicate_refs=0`）；文件本身只有 1 个 `CLOSED_SHELL`（226 面），读侧 `ShapeFix_Solid::Perform` 走 `NbShells != 1` 的 `CreateSolids` 分支（`ShapeFix_Solid.cxx:577-640`，`FixShape` 在 `TranslateShellEncoding` 的 `ShapeFix_Shape` SOLID 臂上调用）把一个不连通外壳拆成两个壳再各自造实体，正是 OCCT 同一分支的行为。写出 2 个 `MANIFOLD_SOLID_BREP`、总面数仍 226，因此两条 `STYLED_ITEM` 也正确。无需修。

**旁支（已修）**：`append_visual_material_styles` / `append_visual_material_occurrences` 原以 `SHAPE_REPRESENTATION` / `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` 为 `STYLED_ITEM` 目标；OCCT `MakeSTEPStyles` 在 `theVisMaterialMode` 下同样走 `FindEntities` 取实体项（`STEPCAFControl_Writer.cxx:1360-1392`），故有视觉材质且无叶样式的文件回读会丢色。修复：新增自由函数 `step::style_items_for(item_ids, shape)`（`write_context/context/emit_topology.rs`，`WriteCtx::style_target_items` 改为委托它），`item_ids` 由 `write_step_model_with_colors_and_items` / `write_step_model_with_subshape_colors_and_items` / `write_step_assembly_with_occurrence_ids_and_items` 给出；三个追加器（`append_assembly_shape_attrs` 的颜色与 `PRESENTATION_LAYER_ASSIGNMENT`、`append_visual_material_styles`、`append_visual_material_occurrences`）都按标签形状解析到实体项，`Compound` 递归到子项，解析不到才退回表示 id。occurrence 覆盖样式按被引用标签（`shape_ref`）的形状查表，`base` 基础样式按同一实体项反查。`PRESENTATION_LAYER_ASSIGNMENT` 同属此错（`WriteLayers` 亦用 `FindEntities`，`cxx:2147-2152`），一并改正。同一处还修了多目标时的 id 复用：`append_visual_material_styles` 原来对每个目标都写同一个 `STYLED_ITEM` 编号（循环里 `next_id = styled + 1`），2 个实体项会产出两条同号记录；现在按目标逐个递增分配。

**旁支（已修）**：STEP 字符串里的非 ASCII 字符被逐字节重拼成 Latin-1 乱码。`step/transfer/entity_parse.rs::flatten_step_body` 用 `bytes[i] as char` 逐字节重建实体 body，`data/occ/ATU01038.step` 的产品名 `ATU01038_中実`（UTF-8 直写，无 `\X2\` 转义）因此变成 `ATU01038_ä¸­å®`，后续按名字查标签（视觉材质、SHUO 名）全部落空。修复：该函数改为按 `char` 迭代（`StepData_StepReaderData.hxx:62` 的源码页默认 UTF-8，`cleanText` 在已解码的 `str` 上工作），去掉字符串外空白的行为不变。同样的逐字节重拼在 `step/write_context/context/helpers.rs::remap_args_to_ids` 和 `step/control/actor_write/helpers/format_entity.rs::remap_one_arg` 里各有一处（`#N` 重映射的 else 分支），改为一次复制一个完整 UTF-8 标量（`chars().next()` + `len_utf8()`）。其余 `bytes[i] as char` 只参与 ASCII 结构比较（`parse_entity_body_text`、`split_complex_members`、`xcaf/convert.rs::scan_entity_body` 等），不重建文本，无需改。

验证：`ATU01038.step` 读入名字与 `PRODUCT` 一致（`ATU01038_中実`），`CafReader` 标签名一致，写出 `PRODUCT('ATU01038_中実',...)`，回读仍一致；`a3n00.stp` 不受影响。视觉材质模式写出的 `STYLED_ITEM` 指向 `MANIFOLD_SOLID_BREP`（2 个实体 2 条不同编号记录，共用 1 个 `PRESENTATION_STYLE_ASSIGNMENT`），回读 Solid 颜色为线性 (0.25,0.5,0.75) 对应的 sRGB (0.5371,0.7354,0.8808)，材质链（`SURFACE_STYLE_RENDERING_WITH_PROPERTIES` + `SURFACE_STYLE_FILL_AREA`）被读侧 `ProcessAsSurfaceStyleUsage` 正确解出。`export_data_obj` 全量导出与 `data/occ-*.obj` 逐文件比对：15 个模型中 14 个顶点/面数一致，`linkrods` 3493/5076 对 3494/5078（撤掉本轮改动后同值，属既有网格偏差，非本轮引入）。`cargo test -p occt-exchange --offline` 128 通过。

