# BOP/布尔 移植忠实度审查（2026-09-20）

> **文件/行号口径（2026-10-20）**：本报告的路径与物理行号是 2026-09-20 基线的记录；其中 `edge_edge/find_solutions.rs` 已被 T-192 拆成 `find_solutions/` 模块目录，复核时按 `_index.md` §0 的表 A / 表 B 定位。

范围：`crates/occt-topo/src/` 的 `bop_*`/`pave_*`/`bopds*`/`int*`/`fclass2d*`/`builder_solid.rs`/`builder_area.rs`/
`shell_splitter*`/`wire_splitter*`/`brep_extrema.rs`/`bop_classify_occt.rs`（R2 `57206a5f` 改名 `algo_tools_classify_faces.rs`）/`algo_tools*`/`boptools_*`/
`intcurvesurface*`/`bean_face*`/`edge_face*`。只读审查：未改任何源码（`specs/_audit/` 为新建）。OCCT 侧对照 `D:\source\OCCT-src`（V8_0_0）。

## 结论摘要（哪条 live 路径上仍是非忠实实现）

忠实内核**存在**：`bop_builder2::BopBuilder` 走 OCCT `BOPAlgo_Builder`/`BOPAlgo_BOP` 的
`FillImages(V/E/W/F/Sh/Sol) → BuildSplitSolids → FillInternalShapes → BuildShape`
（`bop_builder2/arguments.rs:373-475`、`bop_bop.rs:548`、`bop_builder_split_solids.rs:79`（R2 `57206a5f` 改名，行号未变））；点分类用
`brep_class3d::SolidClassifier`（`algo_tools/construct.rs:191`）；同域用 `BopToolsSet`（`bop_tools_set.rs:107`）；
growth/hole 用 `FClass2d::is_hole`（`bop_builder_face_perform.rs:318`（R2 `57206a5f` 改名；`is_hole` 现于 `:347`））。**历史上点名的三条 live 入口至此两条已收口、一条仍登记**（第 1 条 `bop_builder::boolean` 家族与第 2 条 `curved_boolean_full` 曲面分派均已收口，第 3 条 `brepfeat::boolean_feature` 仍登记）：

1. **`bop_builder::boolean`/`boolean_dispatch` 家族**（`bop_builder.rs:45`；被 `brep_pattern.rs:81`、
   `boolean_multi/with_check/compound/...` 使用）：BOPAlgo 之前加了**包围盒不相交短路**（原 `bop_builder.rs:88-89`，**✅ 2026-10-16 已删除，包 P038 / T-168 `ff235d37`** —— `BOPAlgo_BOP::CheckData`（`BOPAlgo_BOP.cxx:106-160`）只要求参数 ≥ 2，`Perform`（`cxx:364`）无条件跑 pave filler，全树无该早退；见发现 12）。
   **✅ 已修**：空面输入的**体素布尔**与**非实体输入的 `boolean_degenerate` 尽力而为**（face∩solid 用**质心**判内外、
   `solid−face` **原样返回 solid**）**均已删除** —— `bop_builder_core::voxel_fallback` 删于 T-41、
   `boolean_degenerate` 整套（含 `degenerate_empty`/`degenerate_non_solid`/`shape_centroid`）删于 T-47；
   空/非实体输入改走 `bop_builder2::builder_bop_with_fuzzy`（= `BOPAlgo_BOP::Perform`+`BuildShape`），
   合法性只由已移植的 `bop_bop::check_data`（`BOPAlgo_BOP::CheckData`，`cxx:140-210`）判定。`boolean_with_check` 的 tol×10/×100 重算**已删除**（2026-10-13，见发现 16）。
2. **`curved_boolean_full` 曲面分派**（`bop_curved/region_trim.rs:409`（该模块已删：T-41 摘除调度、文件 `e77be18e` 删除） ← `boolean_dispatch:215`、`curved_boolean_ext`
   ← `draw/interpreter.rs:422`、`brepfeat/features.rs:320`）：非平面非球面一律走 `general_boolean_trimmed`（样点**多数表决**
   分区 + UV 网格重建 + 空间哈希焊接，`bop_curved/region_trim.rs:42-70,325-401`），球面走解析球冠网格组装（`bop_curved/face_meshing.rs:487`）；**两文件已随 `e77be18e` 删除，以下为删除前读数**。
   **✅ 已摘除（2026-10-14）**：`boolean_dispatch` 的曲面分支改调 `bop_builder::boolean_via_bopalgo`，网格装配已无生产调用点；
   忠实路径的曲面布尔对齐（`FUSE`/`CUT`/`COMMON`）亦已闭环（T-79，见发现 3 处置）。
3. **`brepfeat::boolean_feature`**（`brepfeat/features.rs:318`，公开特征 API）：任何曲面输入**直接体素布尔**
   （`features.rs:335`），产出阶梯状 faceted BRep。

忠实内核内部的近似项（**2026-10-06 复核**）：① 面/实体分类 —— `brep_extrema::is_inside`（`brep_extrema.rs:273`）对
**Solid/CompSolid 已改调忠实 `brep_class3d::SolidClassifier`**（T-38），只有**非实体**形状仍走 7×7 网格射线奇偶
（就地标 **UNPORTED**，`is_inside_mesh:290`）；② 点投影 —— 32×32 网格 + 坐标下降**已删除**
（`int_tools_full/context.rs:194-195`，T-52）；③ draft shell 丢弃「顶点<3」的面 —— `bop_draft_solid_occt.rs::face_is_degenerate`
**已删除**（T-47；`face_is_degenerate` 现仅存在于 `bop_builder_repair.rs`，语义不同）。**仍未修**：~~`bop_curved/region_mesh.rs::classify_face` 的 5×5/8×8 采样分类（发现 7；发现 3 的网格曲面布尔已于 2026-10-14 从生产分派摘除，见该行处置）~~ —— **该文件已于 2026-10-14 随 `crates/occt-topo/src/bop_curved/` 整体删除，发现 7（以及同样只落在 `bop_curved/*` 的发现 4）不再指向任何 live 代码**。（`boolean_with_check` 的容差重算属发现 16，**已于 2026-10-13 删除**。）

统计：**自创 13 条 + 等价替换未登记 3 条 + 已登记 2 条 = 18 条**（其中 3 条仅在测试/死代码路径）。
> **2026-10-14 复核**：发现 **1/2/3/5/6/8/9/10** 已修（见各行「处置」行）；发现 **4/7/12** 仍为自创，发现 **16** 于 **2026-10-13 已修**。
> **2026-10-16 复核（包 P038 / T-168，`ff235d37`）**：发现 **12** 已删除；发现 **4/7** 随 `crates/occt-topo/src/bop_curved/` 于 **2026-10-14** 整体删除而**失效**（不再是 live 代码，也不再有测试断言依赖），本报告到该日为止的三条「仍为自创」至此全部收敛。BOP 家族在 live 入口上不再有非忠实件；剩下的登记项都是「等价替换已登记」（发现 13/14/15/17）或死代码（`boolean_planar_legacy`）。

## 发现

### 1. `boolean_degenerate`：非实体输入"尽力而为"（质心判内外、原样返回输入）
- 判定：**自创**
- 证据：`bop_builder_dispatch.rs:572` `if is_inside(b, &shape_centroid(a)) { Ok(empty_result(op)) } else { single_shape_result(a) }`；`:561` `let mut r = single_shape_result(a); r.warnings.push("degenerate cut: 'b' is not a solid; 'a' returned unchanged")`；`:590` `if is_inside(solid_s, &shape_centroid(other)) { single_shape_result(other) }`
- 是否在 live 路径：**是**。`boolean_dispatch:212-213`（任一操作数非 Solid/闭合 Shell）→ `boolean_multi`/`boolean_with_check`/`boolean_compound`/`boolean_cut_many`/`boolean_fold`（`bop_builder_dispatch.rs:232/439/275/651/627`）。
- OCCT 对应：**未找到**。`BOPAlgo_BOP::CheckData`（`BOPAlgo_BOP.cxx:106-137`）只校验参数个数报 `BOPAlgo_AlertTooFewArguments`；OCCT 对 face∩solid 是**真求交**得到被裁剪的面片，face−solid 得到裁剪后的面。
- 影响：**静默产生错误几何**（Cut 面/开壳 → 返回整个未裁剪输入），只写 warning。门禁：`bop_builder/tests_api.rs:158-183`。
- 建议：标为**未移植**并删除该分支——非实体输入交给 `bop_builder2`（`bop_builder2/arguments.rs:251` 只要求 ≥2 个 argument）。

- **处置（✅ 已修：T-47，2026-09-20 第 50 轮）**：`boolean_degenerate`（含 `degenerate_empty`/`degenerate_non_solid`/`shape_centroid`）**整套删除**（2026-10-06 复核：`crates/occt-topo/src` 内已无该符号）；`boolean_dispatch` 的非实体分支改调 `boolean_non_solid` → `bop_builder2::builder_bop_with_fuzzy`（= `BOPAlgo_BOP::Perform`+`BuildShape`），合法性只由 `bop_bop::check_data`（`BOPAlgo_BOP::CheckData`）判定，空实参按 OCCT 记 `BOPAlgo_AlertEmptyShape` 警告。探针实测：`empty∪box → box(vol=1)`、`box−empty → box`、`empty−box`/`empty∩box → 空`、`empty∪empty → Err too few arguments`、`face∪box` 与 `box−face → Err BOPAlgo_AlertBOPNotAllowed`（OCCT 维数规则）、`z=0.5 平面面 ∩ box → 真正裁剪出的面`。

### 2. `voxel_fallback`：空面输入 → 32³ 体素布尔 → faceted BRep
- 判定：**自创**
- 证据：`bop_builder_core.rs:85` `let mesh = crate::boolean_ops::voxel_boolean(a, b, 32, vop)?;`；`:86` `crate::mesh_to_brep::shape_mesh_to_brep(&mesh)`；`:87` `"non-planar input: fell back to voxel boolean"`
- 是否在 live 路径：**是**。`bop_builder.rs:48-50`（任一操作数无 face）；亦作 `bop_builder_planar.rs:46,51` 的平面性门。
- OCCT 对应：**未找到**。OCCT 无体素/网格布尔；空 shape 由 `CheckData` 报错或按 GF 正常处理。
- 影响：**静默产生错误几何**：阶梯状、分辨率相关的实体替换真解（测试自承 "voxel staircase inflates"，`bop_builder/tests.rs:170-177`（R9 `cdc60599` 改名，行号未变））。
- 建议：删该分支，标为未移植（空输入返回 OCCT alert/空 compound）。

- **处置（✅ 已修：T-41，2026-09-20 第 59 轮）**：`bop_builder_core::voxel_fallback` 已删除（`bop_builder.rs:3-8` 文件头登记）；`bop_builder::boolean` 与 `bop_builder_planar` 的空/非平面输入改走忠实 `bop_builder2::builder_bop_with_fuzzy`（`bop_builder_planar.rs:47-58`），门禁逐项不变。**余项（2026-10-14 订正）**：`boolean_ops.rs:173` 的 `voxel_boolean` 仍在，但已无任何生产调用点（`crates/` 内除自身单测外，唯一出现处是 `bop_builder_planar.rs:46-48` 的说明注释）；`brepfeat::boolean_feature` 的体素曲面路径**已废**——该函数现调 `crate::bop_builder::boolean`（`brepfeat/features.rs:304-311`）。

### 3. `curved_boolean`/`boolean_mesh`：自创网格曲面布尔（球冠 + 网格分类 + 焊接）
- 判定：**自创**
- 证据：`bop_curved/face_meshing.rs:549` `let mesh = boolean_mesh(a, b, op, tol)?;`；`face_meshing.rs:456` `parts.push(mesh_crossing_face(f, a, keep_in, rim_shared, tol));`；`face_meshing.rs:115` `let inside = point_in_solid(centroid, other, tol);`（`bop_curved/` 已随 `e77be18e` 删除，三行为删除前读数）
- 是否在 live 路径：**否（2026-10-14 订正）**。`boolean_dispatch` 的曲面分支已改调 `bop_builder::boolean_via_bopalgo`（`bop_builder_dispatch.rs:227-232`），`boolean_repaired` 亦经 `boolean_dispatch`（`bop_builder_repair.rs:240`）；`curved_boolean_full`（`bop_curved/region_trim.rs:418`）、`curved_boolean_ext`（`bop_curved/general_mesh.rs:298`）——两文件已随 `e77be18e` 删除、`curved_boolean_volume` 在 `crates/` 内只剩测试调用（`tests/massprops_draw_render_gates.rs:39-43`）与 `bop_curved/mod.rs` 单测，无生产调用点。
- OCCT 对应：**未找到**。OCCT 曲面布尔 = `IntTools_FaceFace` 求交曲线 → `BOPAlgo_Builder` 分片 → `BOPAlgo_SplitSolid`，全程解析曲面、无球-球特例。
- 影响：**静默产生错误几何**（结果被 faceted 化、丢解析面；面数随 24×24/32×32 网格而变）。门禁：`tests/massprops_draw_render_gates.rs:39-43`、draw `bool`。
- 建议：标为未移植；曲面分派改走 `bop_builder2::builder_bop_with_fuzzy`，删网格装配。**（✅ 2026-10-14 收口：分派已改走 `boolean_via_bopalgo`，网格引擎已无生产调用点；忠实路径的三项失配亦已修，见下条处置）**
- **处置（✅ 已修：T-79，2026-10-14）**：分派层收口到忠实路径（`boolean_via_bopalgo`）后，忠实路径自身的求交/分片缺陷已修，`bop_curved_probe`（box[-1,1]^3 ∪/∖/∩ cylinder(r=0.4,h=2)）三项全部对齐 OCCT ground truth（Gauss 体积 + 面数 + 单一闭合实体）：`FUSE` `faces=8 solids=1 closed=[true] vol_gauss=8.50265`（GT 8.50265/8 面）、`CUT` `faces=8 solids=1 closed=[true] vol_gauss=7.49735`（GT 7.49735/8 面）、`COMMON` `faces=3 solids=1 closed=[true] vol_gauss=0.50265`（GT 0.502655/3 面）。**根因与修法（均按 `.cxx` 同等分支，未加判据）**：(1) `ShellSplitter`/`BuilderSolid` 用**端点 key 对**判"同一走行方向"（`edge_traversal`），闭合环（seam 边、截面圆）两端点 key 相同 ⇒ 退化成 `(ka,ka)`，任意两个视图恒等 ⇒ `GetEdgeOff`/`RefineShell`（`BOPTools_AlgoTools.cxx:1115-1123`、`BOPAlgo_ShellSplitter.cxx:475-482`）把环上的反向视图误判成同向，盒体因此未被切成"盒−柱"与"柱帽"两片；改为 `shell_splitter::same_traversal`：开边仍比端点 key 对，闭合环改比**起始参数处的 3D 切向**（`BOPTools_AlgoTools2D::EdgeTangent`，`BOPTools_AlgoTools2D.cxx:74-103`）。(2) seam 分裂：`BOPAlgo_PaveFiller::MakePCurves` 的 p-curve 未挂到 split 上，`BOPTools_AlgoTools3D::DoSplitSEAMOnFace`（`AlgoTools3D.cxx:150`）读不到 p-curve 即返回 false（`bop_split_faces_occt.rs` 的 `attach_pcurves`）；同函数 `AlgoTools3D.cxx:155/199` 的 `aDOX = gp_Dir2d::D::NX = (-1,0)` 该处原先给成 `(0,0)`、`aScPr` 两支反了（`bop_split_seam.rs`）。(3) 盒顶面 × 柱面求交曲线的容差已回到 1e-7 量级（探针 `box face 0 x cyl face 2: n=1 kinds=["Circle"] tols=["0.000e0"]`），盒顶面被切开（含 `[0,6.2832]` 圆孔环）、柱侧面按 v=1 切成 `[1.0,2.0]`/`[0.0,6.2832]` 两段，不再是 `area=0.04821` 碎面。**门禁（全绿）**：`cargo test -p occt-topo --lib` = 1276 passed / 0 failed；`bop_builder2_boss` 2、`end-to-end gate suites_integration` 8/5/5/4/9/7/5/5/5/8、`step_obj_gates` 4、doctest 2（1 ignored）全绿（合计 1345 passed / 0 failed）。**保留的历史记录**（分派收口当轮）：`FUSE` 曾为 `Compound faces=11 solids=4 closed=[false,…] vol=10.72000`、`CUT` 盒不变 `vol=8.00000`、`COMMON` `vol=0.11415`。

### 4. `general_boolean_trimmed` + `region_inside_other` 多数表决
- 判定：**自创**
- 证据：`bop_curved/region_trim.rs:65` `} else if inside * 2 >= total { FaceRegion::Inside } else { FaceRegion::Outside }`（模块已删 `e77be18e`）；`:379` `let reg_class = region_inside_other(f, surf.as_ref(), region, other, tol);`
- 是否在 live 路径：**是**。`curved_boolean_full:413-414`（任何含 `Other`/圆/锥/环面的实体）。
- OCCT 对应：**未找到**。"过半点即 Inside" 不属任何 OCCT 分支；OCCT 由 `BOPAlgo_BuilderFace::PerformAreas` + `FClass2d::IsHole` + `IsInside`（`BOPAlgo_BuilderFace.cxx:441-447,518-527`）做拓扑判定。
- 影响：**静默产生错误几何**：薄壁/临界区域整块误判，切掉或保留整片面。
- 建议：标为未移植。

- **处置（2026-10-06 复核：仍未修）**：`inside * 2 >= total` 计票仍在（现 `bop_curved/region_trim.rs:74`（文件已删 `e77be18e`），`:388` 调用 `region_inside_other`），文件内 `:49` 自承 "port-invented"。
- **处置（✅ 已删除：2026-10-14）**：整个 `bop_curved` 模块（含 `region_trim.rs`）随发现 3 一并删除，计票式 `region_inside_other` 不再存在于源码。
- **补充证据（2026-10-14，网格体积链改精确积分后暴露）**：该引擎唯一还断言"体积"的单测 `bop_curved::tests::trimmed_face_box_cylinder_fuse`（`bop_curved/mod.rs:325-346`；模块已删 `e77be18e`，该单测随之移除）本轮失败。实测 `curved_boolean_full(box[-1,1]^3 ∪ cylinder(r=0.4,h=2))` 的结果 **不是实体**：`faces=8 shells=1 closed=false euler=-49 solids=0`，其中 2 个面三角化为零面积、柱侧面只铺出 46% 面积（1.1654 vs 解析 2.5133），与 `volume_via_bopalgo` 的 `faces=8 solids=1 closed=[true] vol=8.50265` 对照可见缺陷在引擎自身。旧的 `brep_gprop::volume`（32×32 UV 栅格 + 顶点散度和，发现 11）对同一结果给 8.749648，恰好落进该单测 `|v - 8.5027| < 5.0` 的带内，因此该断言此前是**靠测量误差蒙过**：新精确积分给 3.167771（网格路径 5.297540），均值都无意义——开壳的"体积"本无定义。- **待定**：`bop_curved` 网格/区域引擎（`region_mesh`/`region_trim`/`face_meshing`/`general_mesh` 的 `curved_boolean*`，仅测试调用）与发现 7 的一并处置（删除 vs 标未移植 + `#[ignore]`）待确认，详见本轮报告。
- **处置（✅ 已删除：2026-10-14）**：`crates/occt-topo/src/bop_curved/` 整个目录（`region_mesh.rs`/`region_trim.rs`/`face_meshing.rs`/`general_mesh.rs`/`mod.rs`）与 `lib.rs` 的 `pub mod bop_curved;` 已删除；唯一还引用它的测试 `tests/massprops_draw_render_gates.rs::trimmed_boolean_preserves_curved_face` 一并删除。计票式 `region_inside_other`（发现 4）与 5×5/8×8 采样分类（发现 7）作为自创项随之从源码消失；`_audit` 保留本条作为历史记录。忠实替代 = `bop_builder::boolean_via_bopalgo`（`BOPAlgo_BOP`）+ `algo_tools_face::compute_state_face_in_solid`。

### 5. `builder_solid::classify_point`/`shell_inside_solid`/`solid_inside_solid`（live 空腔归属）
- 判定：**等价替换未登记**（实为自创分类）
- 证据：`builder_solid.rs:121` `if is_inside(solid, p) { FaceState::In } else { FaceState::Out }`；`:171` `let Some(p) = face_sample_point(&f) else { return false };`（只取首面中心点）；`:521` `if !shell_inside_solid(&self.loops[i], &solids[j], tol) { continue; }`
- 是否在 live 路径：**是**。`BuilderSolid::perform_areas` ← `bop_builder_split_solids.rs:126-131`（R2 `57206a5f` 改名，行号未变） ← `bop_builder2/arguments.rs:472`（所有 Fuse/Cut/Common）。
- OCCT 对应：`BOPAlgo_BuilderSolid.cxx:835-860`（`IsInside`）→ `BOPTools_AlgoTools::ComputeState(Face,Solid)`（`BOPTools_AlgoTools.cxx:889`）→ 点分类 `BOPTools_AlgoTools.cxx:790-802`（`BRepClass3d_SolidClassifier::Perform`）。Rust 换算法（网格奇偶）+ 换输入（单点 vs 整 face 边/角方法）。
- 影响：**静默产生错误几何**：空腔归错 growth → 多算/少算内部空腔。门禁：phase20 / boss / 任意带孔 Cut。
- 建议：改用 `AlgoTools::compute_state`（`algo_tools/construct.rs:191`），并按 `algo_tools_face.rs:533-567` 移植 `ComputeState(Face,Solid)`。

- **处置（✅ 主体已修：T-38，2026-09-20 第 44 轮）**：`builder_solid::classify_point` 现为 `crates/occt-topo/src/builder_solid.rs:158`，其 `:167` 改调 `brep_extrema::is_inside`（实体 ⇒ 忠实 `SolidClassifier::classify`，见发现 6），"单点 vs 整 face 边/角方法"的输入差异仅剩在 `face_sample_point` 的首面中心点选择上（`BOPAlgo_BuilderSolid.cxx:835-860` 的 `IsInside` 语义已由分类器对齐）；`algo_tools::compute_state` 已是 F 分支的忠实入口（T-40）。
- **处置（✅ 收口：T-135，2026-10-15）**：残余的"首面中心点"点选择已按 `BOPTools_AlgoTools::ComputeState(Face,Solid,bounds,ctx)`（`BOPTools_AlgoTools.cxx:666-715`）替换，本项整条闭环：
  - `solid_inside_solid`/`shell_inside_solid`/`classify_point`/`face_sample_point` 四个符号删除，合并为 `builder_solid::shape_inside_solid` = `BOPAlgo_BuilderSolid.cxx:835-861` 的静态 `IsInside`：取 S1 的**首个面**（`cxx:854`）交给 `algo_tools_face::compute_state_face(.., Precision::Confusion())`（`cxx:856-858`，固定 `Confusion()`，调用方 `self.fuzzy` 不再参与，此前 `tol = self.fuzzy.max(1e-7)` 与之不符）；S1 无面时按无限点分类（`cxx:846-849`）= `AlgoTools::is_inverted_solid`。
  - 同一 `ComputeState` 忠实件（`algo_tools_face::{compute_state_face_point,compute_state_face}`：不属于 solid 的非退化边中点 → `PointInFace` → `PointNearEdge` 逐边重试，边重载含无界参数臂 `aT2-10`/`aT1+10`/`0` 与空曲线取首顶点）同时接到 `bopalgo_tools_class::compute_state_by_one_point`（Face 臂）与 `bop_build_common::draft_solid`（改为转发布者，采样件 `point_solid_state` 的 16×16 面采样 + `brep_extrema::is_inside` 奇偶判删除）。
  - `bop_build_solids::classify_solid_state` 由 16×16 采样改 `AlgoTools::compute_state`（`BOPTools_AlgoTools.cxx:790-822` → `BRepClass3d_SolidClassifier`）。
  - `bop_build_solids::face_sample_point` 只剩 `orient_face_outward`（该文件自述的 port-only 开壳定向启发式，无 OCCT 分支）一个用户，函数头已注明；`builder_solid`/`build_ops`/`bopalgo_tools_class`/`draft_solid` 中的副本全部删除。
  - 门禁：`occt-topo --lib` **1251/0**、`step_obj_gates` **4/4**、`export_data_obj` **15/15**（15 个模型 v/f 与包围盒逐位不变）。

### 6. `brep_extrema::is_inside`：7×7 网格三角化射线奇偶（#1/#3/#5 的共同根）
- 判定：**自创**
- 证据：`brep_extrema.rs:267` `let meshes = mesh_faces(shape, 7, 7);`；`:283` `ray_plus_x_hits(&verts[*i], &verts[*j], &verts[*k], &jittered)`；`:269-273` 网格化失败时**用包围盒包含兜底**
- 是否在 live 路径：**是**（经 #1/#3/#5：`bop_builder_dispatch.rs:572,590`、`builder_solid.rs:121`、`bop_builder_splitapi.rs:255`；原列 `bop_curved/region_mesh.rs:90,110` 已随该模块删除（commit `e77be18e`，2026-10-15；本条记录写于删除前 2026-10-14））。
- OCCT 对应：`BRepClass3d_SolidClassifier`（`BOPTools_AlgoTools.cxx:797`）；OCCT 无"网格失败→包围盒"兜底。
- 影响：**静默产生错误几何**：边界附近/薄壳/曲面体大量误判；兜底会把整 box 判为内部。
- 建议：删掉该函数在 BOP 路径的用法，改调 `SolidClassifier`（`brep_class3d.rs`）。

- **处置（✅ 已修：T-38，2026-09-20 第 44 轮）**：`is_inside`（`brep_extrema.rs:273`）对 **Solid/CompSolid** 改调 `brep_class3d::SolidClassifier::classify`（`BRepClass3d_SClassifier::Perform`）；原 7×7 网格 + 抖动射线奇偶实现更名 `is_inside_mesh`（`:290`），**仅留给非实体形状**并就地标 **UNPORTED**（OCCT 对 shell 走 `BRepClass3d_SolidExplorer`，端口未接线）。同批修掉同族真实缺陷：`SolidExplorer` 原先缺 `myMapEV`，现按 `BRepClass3d_SolidExplorer::Init`（`cxx:930-982`）只收非 INTERNAL/EXTERNAL 面的、非退化的边及其顶点。证据：`geometry_pipeline_gates` 3/4 → 4/4、`export_data_obj` 16/16 逐位一致。

### 7. `bop_curved::classify_face`/`point_in_solid`：5×5 UV 样点 + 网格射线构成的面分类
- 判定：**自创**
- 证据：`bop_curved/region_mesh.rs:246` `let (nu, nv) = (5usize, 5usize);`；`:254` `let p = surf.d0(u, v);`；`:258` `if point_in_solid(p, solid, tol) { inside += 1; }`（`classify_face_general` 用 8×8，`:274`）；**该模块已随 `e77be18e` 删除，以下为删除前读数**
- 是否在 live 路径：**是**。`classify_face` ← `bop_curved/face_meshing.rs:412-413,506-507`；`classify_face_general` ← `bop_curved/region_trim.rs:356`（两文件已随 `e77be18e` 删除）。
- OCCT 对应：面-实体状态见 `BOPTools_AlgoTools::ComputeState(Face,Solid)`（`BOPTools_AlgoTools.cxx:660-717`，边/角方法）；同一分类在 `algo_tools_face.rs:533` 已有忠实实现，本文件是**重复且不等价的第二套**。
- 影响：**静默产生错误几何**：跨边界曲面片可被整体当 Inside/Outside，网格密度决定结果。
- 建议：标为未移植，改用 `algo_tools_face::is_internal_face`/`compute_state_face_in_solid`。

- **处置（2026-10-06 复核：仍未修）**：`bop_curved/region_mesh.rs:246` 的 `(5usize, 5usize)` 与 `:254` `point_in_solid` 当时仍在（`classify_face:240` / `classify_face_general:274` 用 8×8）。**2026-10-20 复核**：该模块已随 `e77be18e` 整体删除，上述采样分类已不存在；忠实件 `algo_tools_face.rs:581 compute_state_face_in_solid` 现被同文件分类器 `:525` 调用。
- **处置（✅ 已删除：2026-10-14）**：`bop_curved` 模块随发现 3 一并删除，5×5/8×8 采样分类与第二套 `point_in_solid` 不再存在；接线需求转向现存的 `algo_tools_face::compute_state_face_in_solid`（发现 7 原"忠实件未接线"的缺口仍在 `algo_tools_face.rs` 侧）。

### 8. `IntToolsContext::project_point_on_face`：32×32 网格 + 坐标下降代替 `GeomAPI_ProjectPointOnSurf`
- 判定：**等价替换未登记**（注释只承认平面的问题）
- 证据：`int_tools_full/context.rs:197` `Ok(surface_closest_params(surf.as_ref(), p, 32, 32))`；`brep_surface.rs:238` 双重循环网格扫描；`:252-267` 6 轮四方向坐标下降（非 Newton）
- 是否在 live 路径：**是**。`pave_ef::compute_vf_uv`（`pave_ef.rs:53`）← `pave_vf.rs:73,149,206`（VF 干涉）；亦用于 `bop_build_solids.rs:350,439`。
- OCCT 对应：`IntTools_Context::ComputeVF`（`IntTools_Context.cxx:545-560`）→ `ProjPS` = `GeomAPI_ProjectPointOnSurf`（`IntTools_Context.cxx:247-260`，`Extrema_ExtFlag_MIN`），极值/Newton 精确投影。
- 影响：**静默产生错误几何**：落到错误局部极小 → UV/容差错 → 顶点误并入面（`pave_ef.rs:70` 用 `dist` 放大 vertex tolerance）。
- 建议：改用曲面极值投影（`brep_extrema.rs:203-208` 已用 `point_surface_extrema`）。

- **处置（✅ 已修：T-52，2026-09-20 第 52 轮）**：`IntToolsContext::project_point_on_face`（`int_tools_full/context.rs:195`）已改走忠实 `Extrema_ExtPS`（`ExtPs`），`:194` 就地写明"`surface_closest_params` 兜底已删：`ProjPS` 没有这样的回退"；`brep_surface::surface_closest_params` 的自创 64 点扫描/16×16 栅格/扩窗爬山已删除（求交 half 见 T-52 的行记录）。

### 9. `bop_draft_solid_occt::face_is_degenerate`（顶点<3 丢面）+ 同 TShape 去重
- 判定：**自创**（注释自述 OCCT 会加该面）
- 证据：`bop_builder_draft_solid.rs:41`（R2 `57206a5f` 改名；该「顶点<3 丢面」谓词已按 T-47 删除，`rg vertices_of` 在该文件零命中） `crate::topo_tools::vertices_of(&face.0).len() < 3`；`:49` `if face_is_degenerate(&fc) { return false; }`；`:54` `if iter_children(&shell.0).iter().any(|c| c.same_tshape(face)) { return false; }`
- 是否在 live 路径：**是**。`build_draft_solid_occt` ← `bop_fill_in3d.rs:75` ← `bop_builder2/arguments.rs:470`（每个源实体）。
- OCCT 对应：`BOPAlgo_Builder_3.cxx:329`（`aBB.Add(aShD, aFx);`）与 `:341-343` **无条件 Add**，无退化门、无 TShape 去重。
- 影响：**静默产生错误几何**：合法 split 面被丢弃 → draft shell 开口/少面 → `SplitSolid` 出错误 pieces；去重可吞掉合法重复面。
- 建议：改回无条件 `builder_add`（对齐 `_3.cxx:329`）；须判退化时用 `BRep_Tool::Degenerated`/面积并登记。

- **处置（✅ 已修：T-47，2026-09-20 第 46 轮）**：`bop_draft_solid_occt.rs::add_draft_face_once` 已删掉自创的"顶点 < 3 即丢面"（含 `face_is_degenerate` 辅助），与 `BOPAlgo_Builder::BuildDraftSolid`（`_3.cxx:329/342/357` 无条件 `aBB.Add`）一致（2026-10-06 复核：`face_is_degenerate` 现仅存在于 `bop_builder_repair.rs`，语义为退化面计数，与此条无关）。门禁 topo lib 1293/1、phase3 4/4、phase6 5/5、四道 STEP 门禁、`export_data_obj` 16/16 逐位一致。

### 10. `edge_edge::find_solutions`：采样求解器作为"补集"并入精确解
- 判定：**自创**
- 证据：`edge_edge/edge_edge.rs:368-371` `for h in edge_edge_intersections(&e1, &e2, tol.max(1e-9)) { if r1.contains(h.u1) && r2.contains(h.u2) { solutions.push((h.u1, h.u2, h.point)); } }`；`:292-303` `is_coincident` 用端点投影判重合
- 是否在 live 路径：**是**。`inttools::edge_edge_intersections` 是采样/近似实现（`inttools/mod.rs:8` "fall back to a sampling+refine solver"），而 `EdgeEdge` 是 PaveFiller 的 EE 求解器：`pave_ee_perform.rs:23`、`pave_force_ee.rs:17`、`pave_intersect/mod.rs:46`。
- OCCT 对应：`IntTools_EdgeEdge::FindSolutions`（`IntTools_EdgeEdge.cxx:290,353`）= 包围盒递归 + 区间细分；`IsCoincident`（`:247`）用 `GeomAPI_ProjectPointOnCurve` 成段比较。
- 影响：**可能静默产生错误几何**：采样补集引入伪交（伪 pave/section 边）或漏窄区间真交（实体不闭合）；重合段缺失使 `CommonPrt`/重合边处理失效。
- 建议：按 `IntTools_EdgeEdge.cxx:290-353` 移植（含 `ComputeLineLine:902`、`FindBestSolution:826`），删采样补集与投影式 `is_coincident`。

- **处置（✅ 主体已修：T-47 删补集 → T-77 移植递归）**：T-47（第 57 轮）删除"把采样器 `edge_edge_intersections` 的解当补集并入"那段，只保留"距离在容差内的极值即交点"；**T-77（批 80 / R2-1）**把 `IntTools_EdgeEdge::FindSolutions` 的 bbox 递归与全部 helper（`DistPC`/`FindDistPC`/`AddSolution`/`FindBestSolution`/`TypeToInteger`/`ResolutionCoeff`/`Resolution`/`CurveDeflection`/`IsClosed`）逐段移植进新文件 `crates/occt-topo/src/edge_edge/find_solutions.rs`（`find_solutions:566`、`find_solutions_range:629`），替代判据与其 Newton polish/`merge_solutions` 去重整体删除。**余项 R2-17**：`perform` 的 `(Circle, Circle)` 快路径 OCCT 不存在。

### 11. `brepfeat::boolean_feature`：曲面输入直接用体素布尔
- 判定：**自创**
- 证据：`brepfeat/features.rs:334` `let resolution = resolution_for(solid, tool, tol);`；`:335` `let mesh = crate::boolean_ops::voxel_boolean(&solid.0, tool, resolution, vop)?;`
- 是否在 live 路径：**是**（公开特征 API：凸台/凹槽/加强筋/拔模）。
- OCCT 对应：**未找到**（`BRepFeat_MakePrism`/`BRepFeat_MakeDPrism` 内部走 `BRepAlgoAPI` 真布尔）。
- 影响：**静默产生错误几何**：曲面特征的体积/拓扑由体素分辨率与自定 `resolution_for` 决定。
- 建议：标为未移植；接 `bop_builder2::builder_bop_with_fuzzy`。

- **处置（2026-10-14 订正：主体已修）**：`boolean_feature` 已改走忠实路径——`crate::bop_builder::boolean`（`BOPAlgo_BOP`，`brepfeat/features.rs:304-311`），`voxel_boolean` 曲面路径已从该函数删除。**余项（2026-10-15 订正）**：`resolution_for` 已随死代码一并删除；同族自创件的**圆柱夹具已解阻塞并落地**——`translated_mesh_cylinder`+`mesh_cylinder(..,24)` → `translated_cylinder`（`BRepPrimAPI_MakeCylinder`），`box ∪ boss` = 4.157080、`box ∪ 贯通 boss` = 2.565487（精确/裁剪值），证明 `BOPAlgo_BOP` 曲面分支可用。**剩余的是 `revolve_profile_about` 的解析旋转体工具**，但缺口不在 `BOPAlgo_BOP` 而在 `sweep_revolve`（未按 `BRepSweep_Revol`/`BRepPrim_OneAxis` 的 wire/seam/pcurve 约定建面），见 T-125 (2b)。

### 12. `bop_builder::boolean` 包围盒不相交短路
- 判定：**等价替换未登记**
- 证据：`bop_builder.rs:54-56` `if !bbox_a.is_void() && !bbox_b.is_void() && bbox_a.is_out_box(&bbox_b) { return Ok(disjoint_result(a, b, op)); }`；`bop_builder_core.rs:62` 该结果 `faces: vec![], solid: None`
- 是否在 live 路径：**是**（`brep_pattern.rs:81`、`brepfeat`、`curved_boolean*` 的平面分支）。
- OCCT 对应：**未找到**。`BOPAlgo_BOP.cxx` 无 `IsOut`/`Bnd_Box`；`Perform`（`:431` 起）直接 `CheckData` → PaveFiller。
- 影响：几何通常等价（Fuse=compound、Cut=原对象、Common=空），但 `faces` 为空 → 调用方按 face 继续处理会静默丢面；`shape_bbox` 本身是几何采样实现的包围盒，短路条件比 OCCT 乐观。
- 建议：登记为等价替换或删除，让 PaveFiller 自判无干涉。

- **处置（✅ 2026-10-16 已删除：包 P038 / T-168，commit `ff235d37`）**：短路整段从 live 入口 `crates/occt-topo/src/bop_builder.rs::boolean` 删除，两操作数一律交给 `boolean_via_bopalgo`（= `bop_builder2::builder_bop_with_fuzzy` → `BOPAlgo_BOP`）。cxx 依据：`BOPAlgo_BOP::CheckData`（`BOPAlgo_BOP.cxx:106-160`，转发 `BOPAlgo_Builder::CheckData` `BOPAlgo_Builder.cxx:129-140`）只要求参数 ≥ 2，`BOPAlgo_BOP::Perform`（`cxx:364`）与 `PerformInternal1`（`cxx:422`）无条件跑 pave filler；全树无包围盒早退。文件头原句「Disjoint bounding boxes short-circuit」改为记录该 cxx 证据与 finding 12 编号。`bop_builder_planar::boolean_planar_legacy`（非 live leftover）内的同一短路保留未动，`bop_builder_core::disjoint_result` 因此仍有使用点。门禁：`occt-topo --all-targets` 0 error / 413 warnings、`occt-topo --lib` **1251/0**、`step_obj_gates` **4/4**（23 条面积比与 23 条 `ours v=/f=` 行与 P037 的 `.target-gate/t167/gates-raw.txt` 逐字一致）、`export_data_obj` **15/15** 逐字一致；`phase4..10/19/20` 与 `bop_builder2_boss` 全绿。**诚实边界**：这 15 个导出模型与 23 个对拍模型上没有不相交的布尔操作数，故四道门禁只证明无回归；删短路的依据是 cxx 无该分支，不是读数差异。

### 13. `close_open_shells` + `geometrically_open`：OCCT 没有的 section 面重挂/几何开口丢壳
- 判定：**等价替换已登记**（`builder_solid.rs:36-40` 已写明 translation boundary）
- 证据：`builder_solid.rs:426` `let shells = crate::bop_build_solids::close_open_shells(splitter.shells(), &self.shapes);`；`:431` `if crate::bop_build_solids::geometrically_open(&sh) { continue; }`；`bop_build_solids.rs:284-290` 按"开边集被包含"重挂 loose face
- 是否在 live 路径：**是**（`BuilderSolid::perform_loops` ← `SplitSolid::perform` ← 所有布尔）。
- OCCT 对应：`BOPAlgo_BuilderSolid.cxx:223` 取闭合 shell 后不再重挂；`BOPAlgo_Builder_3.cxx:502-511` 的 IN 面本就成对 FWD/REV 交给 `BOPAlgo_SplitSolid`。Rust 以"共享 section 面 TShape"代替 OCCT "每片各自持一份面"。
- 影响：`geometrically_open` 会**丢弃**几何开口的 shell（OCCT 不会）→ 少算区域；重挂判据为几何包含，可能挂错面。
- 建议：保持登记，补"每源实体 piece 数/总体积恒定"门禁；丢壳改为报 alert 而非 `continue`。

### 14. `bop_geomlib_closed::geomlib_is_closed`：23 点 iso 采样代替 BSpline 极点比较
- 判定：**等价替换已登记**
- 证据：`bop_geomlib_closed.rs:14-15` `* Other / offset / revolution → sampled iso-curves (23 samples, matching OCCT nbp = 23)`；`:17-20` `BSpline/Bezier pole comparison (IsBSplUClosed / IsBzUClosed) is replaced by the same sampled iso test`
- 是否在 live 路径：**是**（`bop_build_faces` 判断 closed edge 的 split 是否为 seam）。
- OCCT 对应：`GeomLib.cxx:2693` `GeomLib::IsClosed`，BSpline 分支为极点比较（精确）。
- 影响：可能漏"两端 iso 只在极点相接"的闭合（漏 seam 分裂）或误判（伪 seam 多切面）→**改变拓扑面数**。
- 建议：登记；待 `dyn Surface` 暴露极点/`IsUClosed` 后改回精确判据。

### 15. `bop_split_seam`：`Geom2dAPI_ProjectPointOnCurve` 的 AABB/采样替代
- 判定：**等价替换已登记**
- 证据：`bop_split_seam.rs:7-8` `//! AABB / sampling stand-in for Geom2dAPI_ProjectPointOnCurve. Dual p-curves are stored with GeometryRegistry::set_edge_pcurves.`
- 是否在 live 路径：**是**（`BOPTools_AlgoTools3D::DoSplitSEAMOnFace`，由 `bop_build_faces` 调用）。
- OCCT 对应：`BOPTools_AlgoTools3D.cxx:275` `Geom2dAPI_ProjectPointOnCurve aProjPC1, aProjPC2;`
- 影响：seam pcurve 的 2D 参数偏移（AABB 近似）→ seam 边分裂参数偏；曲面本身不变，拓扑点参数变。
- 建议：登记；后续接 `occt_geom2d` 投影 API。

### 16. `boolean_with_check` 的 tol×10/×100 重算 + `heal_tolerance` 的 8·tol 滤边（✅ 2026-10-13 已修）
- 判定：**自创**
- 证据：`bop_builder_dispatch.rs:444-446` `for &scale in &[10.0f64, 100.0] { let nt = tol * scale; let candidate = boolean_dispatch(a, b, op, nt)?; ... }`；`bop_builder_splitapi.rs:340` `crate::shhealing::remove_small_edges(&s1, tol * 8.0)`
- 是否在 live 路径：**否（公开 API，不在门禁/导出路径）**。`boolean_with_check` 仅被 `bop_builder_report.rs:369` 与测试调用。
- OCCT 对应：**未找到**。"跑三遍取问题最少者"不是 OCCT 控制流（OCCT 只有单一 `myFuzzyValue`，由 `BOPAlgo_Options::SetFuzzyValue` 设一次、`BOPAlgo_Builder::Perform` 消费）；`8·tol` 不是 `ShapeFix` 参数。
- 影响：若被外部调用会**静默给出与请求容差不一致的几何**（以 100×tol 算出的结果）。
- **处置：✅ 已修（2026-10-13）**。
  - `boolean_with_check`（`bop_builder_dispatch.rs:504`）删除 tol×10/×100 重算，改为按请求容差**单次**布尔，验证问题只作 warning 附回；`bop_builder_report.rs::boolean_repaired_with_check` 文档同步。
  - `heal_tolerance`（`bop_builder_splitapi.rs:323`）：`remove_small_edges` 从 `edge_length(e, 8) < min_len` + UnionFind + 直线段重建，改为忠实 `ShapeFix_Wire::FixSmall`（`ShapeFix_Wire.cxx:538-553`）+ `ShapeAnalysis_Wire::CheckSmall`（`ShapeAnalysis_Wire.cxx:765-835`：端点 + 曲线/抬升 pcurve 中点双判，**无弧长阈值**）+ `FixConnected`（`cxx:1459-1468`）；`weld_coincident_vertices` 的端点替换改 `ShapeBuild_Edge::CopyReplaceVertices`（`ShapeBuild_Edge.cxx:59-140`，保留原曲线，不再改成直线）；`remove_degenerate_faces`（"边界边 < 3"）换成 `ShapeFix_Face::FixSmallAreaWire`（`ShapeFix_Face.cxx:2331-2394`）+ `ShapeAnalysis_Wire::CheckSmallArea`（`ShapeAnalysis_Wire.cxx:2004-2098`）。`weld_coincident_vertices` 本身是端口 `TShape` 共享工具（非 OCCT 原语，已就地 UNPORTED 标注）。
  - 门禁：`occt-topo` 全量 **1345 passed / 1 ignored / 0 failed**（14 suites）；`step_obj_gates` **4/4**。

### 17. `bop_build_solids_leftover`：包围盒量化去重 + 已删的 `merge_sharing_faces`
- 判定：**自创**（模块自述 UNPORTED）
- 证据：`bop_build_solids_leftover.rs:176-186`（模块已删：T-27，commit `32a51e41`） `UNPORTED: a merge_sharing_faces pass used to run here. ... OCCT has no such stage`；`:452` `let q = |x: f64| (x / 1e-6).round() as i64;`；`:135` `if piece_bbox_volume(&p) < 1e-9 { continue; }`
- 是否在 live 路径：**否（死代码，仅测试）**。`bop_build_solids_leftover_tests.rs:263,418`（同批 `32a51e41` 删除）；模块头 `:3-6` 自述 "Not called by `BopBuilder`"。
- OCCT 对应：`BOPAlgo_Builder_3.cxx:579-616`（只有 `aMST` face-set intern，无合并、无包围盒去重）。
- 影响：无（死代码）；但 `piece_center`（`:465`）按包围盒中心分类、包围盒体积丢件是第二批自创规则，若误接线会截断合法区域。
- 建议：保留 UNPORTED 标注，或删除以免误用。

### 18. `bop_build_faces::group_wires_as_areas`：用"严格包含"替代 `FClass2d::IsHole`
- 判定：**自创**
- 证据：`bop_build_faces/builder_like.rs:197-203` `/// FClass2d::IsHole is deliberately *not* used for the growth/hole decision`；`:227` `if j != i && loop_contains(oes, &wire_edges[i]) { hole = true; break; }`
- 是否在 live 路径：**否（仅测试）**。调用点仅 `bop_build_faces/mod.rs:336-388` 两个 `#[cfg(test)]`；live 的是 `bop_builder_face_perform.rs:292`（`:318-319` 正确用 `FClass2d::is_hole`；R2 `57206a5f` 改名，`is_hole` 现于 `:347`）。
- OCCT 对应：`BOPAlgo_BuilderFace.cxx:441-447`（`IsGrowthWire` + `aClsf.IsHole()`）。
- 影响：无（live 已用忠实实现）；风险是这套"故意不用 FClass2d"的实现被接线回主路径，会把 growth/hole 判成"嵌套即孔"，对分离片/相切环出错。
- 建议：删除该实现，或让测试改调 `builder_face_occt`。

### 19. `bop_split_seam` 同类的 `BOPAlgo_WireSplitter` 三臂（2026-10-15 发现并修复）

- 判定：**自创替代（已修）**
- 证据（修复前）：
  - `crates/occt-topo/src/wire_splitter_block.rs:580-655` 的 `uv_tolerance_2d` 手抄了一遍
    `GeomAdaptor_Surface::U/VResolution`，并在 `SurfaceOfRevolution`(V) / `SurfaceOfExtrusion`(U)
    两臂退回有限差分 `fd_uv_tolerance`（`t3/|dS/du|`）；同时缺
    `Geom_RectangularTrimmedSurface` 下基（`GeomAdaptor_Surface.cxx:423-430`）、缺
    `GeomAbs_OffsetSurface` 臂（`cxx:1882-1885`、`:1944-1947`）、缺锥面无界守卫
    （`cxx:1855-1858`），锥面半径用 `d0(0,v)`/`d0(PI,v)` 采样而非
    `S->VIso(V)->Radius()`（`cxx:1861-1866`）。
  - `:543-554` 的 `curve2d_radius` 内联 `|D1 x D2| / |D1|^3`，其守卫用 `n2 <= PConfusion`
    （`|D1|^2` 对 `1e-9`）量纲不符，取代 `GeomLProp_CLProps2d`
    （`BOPAlgo_WireSplitter_1.cxx:797-807` 的 `IsTangentDefined()`/`Curvature()`）。
  - `:771` 的 `refine_angle_2d` 用 3D 边参数当顶点参数；OCCT 取 **pcurve** 参数
    （`aTV = BRep_Tool::Parameter(aV, aE, myFace)`，`cxx:1060`）。
- 是否在 live 路径：**是**。`wire_splitter_block::split_block` ← `wire_splitter.rs:329/349/365/486`
  （`WireSplitter` ← BOP）。
- OCCT 对应：`BOPAlgo_WireSplitter_1.cxx:768-840`（`Angle2D`）、`:859-901`
  （`Tolerance2D`/`UTolerance2D`/`VTolerance2D`）、`:1060`（`RefineAngle2D`）。
- 修法（同分支）：`uv_tolerance_2d` 改为转发唯一忠实件
  `occt_geom::approx_same_parameter::{u_resolution,v_resolution}`（另 4 处调用点已在用），删除
  手抄 switch 与 `fd_uv_tolerance`；`angle_2d` 改
  `GeomLPropCLProps2d::new(c, tv, 2, PConfusion())` + `is_tangent_defined()` + `curvature()`；
  `refine_angle_2d` 的 `aTV` 改 `vertex_parameter_on_face`（即 3 参数版
  `BRep_Tool::Parameter(V,E,F)`，`BRep_Tool.cxx:1519-1652`）；同批删掉同类的死件
  `curve_resolution`、未用的 `CurveKind`/`Curve2d` import。
- 影响：2D 容差与 2D 楔角被 wire splitter 用来决定块的拆分方向；旧实现在回转/拉伸面上给出
  与 OCCT 差一个量级的 `dt`。
- 门禁（2026-10-15）：`--lib` 1251/0、`step_obj_gates` 4/4、`export_data_obj` 15/15 且 15 个模型
  顶点/面数与包围盒逐位一致；`cargo check` 五 crate 0 error（`occt-topo` 警告 375 → 373）。

### 20. `make_blocks_full` 用 `BOPDS_DS::UpdateCommonBlock` 注册新建 common block（✅ 2026-12-05 已修）

- 判定：**控制流错配（已修）**
- 证据（修复前）：`pave_blocks/make_blocks.rs:172-175`
  `for cb in groups { f.ds_mut().update_common_block_with_fuzzy(&cb, fuzzy_value); }`。
  该函数是 `BOPDS_DS::UpdateCommonBlock`（`BOPDS_DS.cxx:557-653`）的移植，只负责把**已注册**
  common block 的成员 pave block 重新切分、并把切分出的块重新 `SetCommonBlock`；入口第一条就是
  `if (!aPaveBlocksOfCommonBlock.First()->IsToUpdate()) return;`（`cxx:563`）。
  `make_blocks_full` 交进来的分组块是**新分组**：不带 extra pave、未标 `is_to_update`，于是
  逐个被该守卫早退，`common_blocks` 始终为空。
- 引入时间：commit `dbd56433`（"Port HLR wireframe pipeline and align BOP edge sharing with
  OCCT"）把原来的 `self.common_blocks.push(cb.clone())` 换成忠实的 `UpdateCommonBlock` 移植，
  没有同时补上注册入口。
- OCCT 对应：分组注册走的是另一条路 —— `BOPAlgo_Tools::PerformCommonBlocks`
  （`BOPAlgo_Tools.cxx:215-241`）：把收集到的 pave blocks 组成一个 `BOPDS_CommonBlock`，再对每个
  成员调 `pDS->SetCommonBlock(aPB, aCB)`；`BOPDS_DS::SetCommonBlock`（`cxx:691-695`）只是
  `myMapPBCB.Bind`。`BOPDS_DS` 本身**没有** common-block 列表容器（`myCommonBlocks` 在 OCCT 中
  不存在）；端口用 `Vec<BopdsCommonBlock>` 顶替 `myMapPBCB`，因此"绑定"等价于把 CB 记入该 Vec。
- 影响：6 个既有单测失败 —— `bopds::tests::common_block_updates_and_pool_grows`、
  `bopds::tests::release_pave_blocks_keeps_common_block_members`、
  `pave_blocks::tests::make_blocks_full_groups_{by_shared_bound_vertices,parallel_edges_with_same_range,three_edges_sharing_interval,records_two_intervals_on_same_edge}`。
  `make_blocks_full` 当前**无 live 调用点**（仅本模块单测），故不影响导出/布尔基线。
- **处置：✅ 已修（2026-12-05）**：
  - `make_blocks.rs` 的分组注册改为 `f.ds_mut().set_common_block(pb, cb.clone())` 逐成员绑定
    （= `PerformCommonBlocks` + `SetCommonBlock`），并在函数文档里写明为何**不能**改走
    `update_common_block`。
  - `bopds.rs::update_common_block_with_fuzzy` 补上 `cxx:649-652` 的替换语义：切分重建后先
    `retain` 掉含旧成员的注册项，再推入重建出的子 common block（OCCT 靠按句柄的 map 覆盖，
    内容寻址的 Vec 必须显式删除）。
  - 两个编码了旧行为的单测改为走忠实路径：`common_block_updates_and_pool_grows` →
    `common_block_registration_binds_pave_blocks`（构造真实 pave block 后 `set_common_block`，
    断言 `is_common_block` / `common_block` 回读，删掉 OCCT 里不存在的"懒分配 pave-block 槽"
    断言）；`release_pave_blocks_keeps_common_block_members` 改为绑定真实 block 后再
    `release_pave_blocks`（对应 `BOPDS_DS.cxx:1523` 的 `if (IsCommonBlock(aPaveBlock)) continue;`）。
  - 门禁：`occt-topo --lib` **972 passed / 0 failed**（修前 966 / 6）；`step_obj_gates` **4/4**；
    `fuse_box_cylinder_is_closed_solid` **1/1**；`export_data_obj` 15/15、15 个模型顶点/面数与
    `data/occ-*.obj` 逐一相等（`linkrods` 3494/5078）。

### 21. `bopds::add_face_to_common_block`：无调用方的非忠实 `FillMap`+`PerformCommonBlocks` 复刻（✅ 2026-12-05 已删）

- 判定：**自创复刻（死代码，已删）**
- 证据（删除前）：`bopds.rs:668` `pub fn add_face_to_common_block(&mut self, n_e, t1, t2, n_f)`，
  在全仓 **无任何调用方**（`rg add_face_to_common_block` 仅命中定义本身）。它按
  `contains_index(n_e) && contains_range(t1, t2, 1e-7)` 找 CB、找不到就新建一个只带
  `indices + ranges + faces` 的 CB，与 OCCT 有两处实质差异：`PerformCommonBlocks`
  （`BOPAlgo_Tools.cxx:212`）新建 CB 时先 `aCB->AddPaveBlock(aPB)`（块列入 `myPaveBlocks`，
  后续 `PaveBlock1()` / `ComputeToleranceOfCB` 都依赖它），且 `cxx:240-242` 在
  `SetCommonBlock` 后必算 `ComputeToleranceOfCB` 并 `SetTolerance`。
- **live 路径已由另一处忠实移植承担**，无需该函数：
  - `bopalgo_tools.rs:42` `fill_map_pb_face` ↔ `BOPAlgo_Tools::FillMap(aPB, nF, …)`
    （`cxx:91-104`）；
  - `bopalgo_tools.rs:151` `perform_common_blocks_faces` ↔ `BOPAlgo_Tools::PerformCommonBlocks`
    的 face-list 重载（`cxx:191-243`）：逐条目 `IsCommonBlock` → 复用或
    `new BOPDS_CommonBlock + AddPaveBlock`，`aNewFaces` 去重后 `AppendFaces`，`SetCommonBlock`，
    最后 `ComputeToleranceOfCB` + `SetTolerance`（`cxx:240-242`）。
  - 调用点：`pave_ef_perform.rs:389`、`pave_force_ef.rs:353`（对应 `BOPAlgo_PaveFiller_5.cxx:437`
    / `:564` 的 `FillMap` + `:576` 的 `PerformCommonBlocks`）。
- 影响：无运行影响（死代码）；风险是日后被接线回主路径时静默产出没有 pave-block 列表、
  `PaveBlock1()` 为 `None`、tolerance 恒为 0 的 CB。
- **处置：✅ 已删（2026-12-05）**。`bopds.rs` 的 `add_face_to_common_block` 整体移除。
  门禁：`occt-topo --lib` **972 passed / 0 failed**；`step_obj_gates` **4/4**；
  `export_data_obj` 15/15 顶点/面数与 `data/occ-*.obj` 基线一致（`linkrods` 3494/5078）。
- **留存的已知偏离（未改）**：OCCT 的 `aMPBLI` / `myMapPBCB` 以 **pave-block 句柄**为键，
  端口用内容寻址 —— `PbKey = (edge, first.to_bits(), last.to_bits())`
  （`pave_ff_exist.rs:31-35`），同边同参数的两个不同块对象会折叠为一个 map 条目；
  `myMapPBCB` 也被 `Vec<BopdsCommonBlock>` 顶替（OCCT 无 `myCommonBlocks` 列表容器）。

### 22. `pave_de::de_fill_paves`：`FillPaves` 的线/非线分支配错、交集引擎走 extrema、`Edge()` 回退到 `OriginalEdge()`（✅ 2026-12-05 已修）

- 判定：**自创替代 + 控制流错配（已修）**
- 证据（修复前）：`crates/occt-topo/src/pave_de.rs` 的 `de_fill_paves`
  - `:134-138` `let n_e = if pb.edge() != 0 { pb.edge() } else { pb.original_edge() };`。
    OCCT 是 `int nE = aPB->Edge(); if (nE < 0) continue;`（`BOPAlgo_PaveFiller_8.cxx:277-280`）——
    `BOPDS_PaveBlock::myEdge` 由构造函数置 `-1`（`BOPDS_PaveBlock.cxx:31`），只有
    `MakeSplitEdge`（`_8.cxx:205`）与退化边臂（`:122`）才 `SetEdge`，**从不**回退到
    `OriginalEdge()`。端口把"无 edge"的块也拿去求交。
  - `:149-155` 的 `if curve2d_is_line(c2d) { intersect_curves(...) } else { let (t1,t2) = edge_parameters(&e); let _ = (t1,t2); intersect_curves(...) }`：
    两个分支送入完全相同的参数，`t1/t2` 被显式丢弃。OCCT 的两臂是
    `aGAC2.Load(aC2D)`（`Geom2d_Line` 按线自身无界范围装载）与 `aGAC2.Load(aC2D, aT1, aT2)`
    （其余按 pcurve 存储范围装载）（`_8.cxx:292-301`），随后
    `Geom2dInt_GInter aGInter(aGAC1, aGAC2, aTolInt, aTolInt)`（`:303-304`）。
  - `curve2d_is_line`（`:38-54`）用 3 点叉积 `cross < 1e-6 * scale` 做**几何**判线；
    OCCT 是 `occ::down_cast<Geom2d_Line>(aC2D)`（`:294`）的**类型**判定。
  - 交集引擎用 `geom2d_api::intersect_curves`（`Extrema_ExtCC2d` + 距离阈值过滤），
    而本处 OCCT 走忠实件 `Geom2dInt_GInter`；`FillPaves` 只读 `Point(i).ParamOnFirst()`
    并在 `IsDone() && NbPoints()` 为假时转投影（`_8.cxx:305-329`），端口原写法把
    "未完成"与"无交点"混为同一个空 `Vec`。
- 是否在 live 路径：**是**。`de_fill_paves` ← `BOPAlgo_PaveFiller::ProcessDE`（`_8.cxx:98`）
  → 退化边在面内的拆分点，直接决定布尔结果的 pave/边切分。
- OCCT 对应：`BOPAlgo_PaveFiller_8.cxx:224-331`（`FillPaves`）。
- 修法（同分支）：
  - `n_e` 改 `pb.edge()`，`0`（端口的"未设"哨兵）即 `continue`，删除 `original_edge()` 回退；
  - 退化边 adaptor 的域按 `domain_over_range(c2d_de, td1, td2, tol_int)` 每函数算一次
    （`aGAC1.Load(aC2DDE, aTD1, aTD2)` 在循环外，`ComputeDomain` 是纯函数）；
  - 线臂用无界 `IntRes2dDomain::new()`，非线臂用 `domain_over_range(c2d, t1, t2, tol_int)`
    （`t1/t2` 取自原先被丢弃的 `BRepTool::edge_parameters`）；
  - 交集改 `Geom2dIntGInter::perform(c1, d1, c2, d2, tol_int, tol_int)`，
    `is_done() && nb_points() > 0` 才走 `ParamOnFirst()` 循环，否则走投影臂；
  - `curve2d_is_line` 改 `geom2d_int::geom2d_curve_type(c) == GeomAbsCurveType2d::Line`
    （即 `Geom2dInt_Geom2dCurveTool::GetType` 的 `gp_Lin2d` 判定）。
- 门禁（2026-12-05）：`cargo check -p occt-topo --lib` **0 error**；`occt-topo --lib`
  **972 passed / 0 failed**；`fuse_box_cylinder_is_closed_solid` **1/1**；`pave_filler_gates`
  **5/5**；`step_obj_gates` **4/4**（162.68s）；`export_data_obj` 15/15，且 stashed 前后
  15 个模型的 `v=/f=` 行**逐字相同**（`Cone` 195/301、`Cylinder` 146/140、`Sphere` 642/1244、
  `Torus` 1369/2592、`Shape` 6150/11372、`linkrods` 3494/5078、`screw` 600/790，
  与 HEAD 基线一致；`screw` 的 `601/792` 是 `mesh-exchange.md` 冻结表里的更早期口径读数）。
- **诚实边界**：15 个导出模型里退化边的 pcurve 没有 `Geom2d_Line` 命中，故线/非线两臂的
  差异在这批实例上不可观测；门禁只证明无回归，不证明该臂本身。
- 收尾（2026-12-05，同轮）：`crates/occt-topo/src/pave_blocks/split_edges.rs` 里还有一份**同名的
  旧 `ProcessDE` 副本**（`find_pave_blocks` / `fill_paves` / `add_split_point` /
  `make_split_edge_de` / `make_degenerate_split_edge` / `process_de`，仍走 `geom2d_api::intersect_curves`
  且无 `Geom2dInt_GInter`），全仓无调用方（"live" 入口是 `pave_de::de_process` ←
  `pave_filler/filler.rs:501`）。已**整块删除**，`pave_blocks/mod.rs` 表头指向 `crate::pave_de`；
  随之无用的 prelude 重导出 `intersect_curves`/`project_point_on_curve`/`TopoBuilder`/`GpPnt`
  （`GpPnt` 改在测试模块内引入）一并清除。门禁复跑：`occt-topo --lib` **972/0**、
  `pave_filler_gates` **5/5**、`step_obj_gates` **4/4**（129.13s），`cargo check --workspace
  --all-targets` 0 error。

### 23. `wire_splitter_block::refine_angle_2d`：`RefineAngle2D` 的 `IntRes2d_Domain` 缺失、交集走 `Extrema`、手工参数过滤（✅ 2026-12-05 已修）

- 判定：**自创替代（已修）**
- 证据（修复前）：`crates/occt-topo/src/wire_splitter_block/refine.rs` 的 `refine_angle_2d`
  - 调用 `occt_geom2d::geom2d_api::intersect_curves(c, &line, tol_int)`，即当时的
    `Extrema_ExtCC2d` + `distance <= tol` 过滤路线；OCCT 本体是
    `Geom2dInt_GInter aGInter; aGInter.Perform(aGAC1, aDomain1, aGAC2, aDomain2, aTolInt, aTolInt)`
    （`BOPAlgo_WireSplitter_1.cxx:1080`）。
  - OCCT 的 `aDomain1.SetValues(aP1, aT1, aTolInt, aP2, aT2, aTolInt)`（`cxx:1067-1068`）——
    首个端点的容差是 **`aTolInt`(1e-10)**，不是 pcurve 的 `aTol`；`aDomain2` 是默认构造的
    `IntRes2d_Domain`（无界，`cxx:1050` 的未初始化域），对应 `aGAC2.Load(aLi)`（`cxx:1078`）
    把直线按自身无界范围装载。端口两侧都没传域，改用事后 `if p.u1 < t1 - tol_int || p.u1 > t2 + tol_int`
    手工裁参数——OCCT 里没有这段。
  - 循环 `for (j = 1; j <= aNbP; ++j)`（`cxx:1089`）是 1-based；端口用 0-based。
- 是否在 live 路径：**是**。`refine_angle_2d` ← `refine_angles` ← `BOPAlgo_WireSplitter::SplitBlock`，
  决定不规则 connexity block 的走边角度。
- OCCT 对应：`BOPAlgo_WireSplitter_1.cxx:1033-1125`（`RefineAngle2D`）。
- 修法（同分支）：
  - `domain1 = IntRes2dDomain::bounded(&c.d0(t1), t1, tol_int, &c.d0(t2), t2, tol_int)`，
    `domain2 = IntRes2dDomain::new()`（无界），`Geom2dIntGInter::perform(c, &domain1, &line,
    &domain2, tol_int, tol_int)`；`!is_done()` 即 `continue`（`cxx:1081-1084`）；
  - 删除手工 `[t1, t2]` 参数过滤与 `max_dt` 之外的自创条件，只保留 `cxx:1094-1099` 的
    `aT2j > aT2max && |aT1j - aTV| < MaxDT`；
  - `Point(j)` 改 1-based（`cxx:1089-1090`）。
- 门禁（2026-12-05）：`occt-topo --lib` **972/0**；`pave_filler_gates` **5/5**；
  `step_obj_gates` **4/4**（86.99s）；`export_data_obj` 15/15，`v=/f=` 与 HEAD 基线逐字相同。

### 24. `geom2d_api::intersect_curves` 与 `curve_ops::curve2d_intersections`：线/线快捷 + extrema 交点伪装（✅ 2026-12-05 已修）

- 判定：**自创替代（已修）**
- 证据（修复前）：
  - `crates/occt-geom2d/src/geom2d_api.rs` 的 `intersect_curves`：两侧都是"几何直线"
    （`curve_as_line` 用 `d2(0)` 范数 < 1e-20 判定，即**自创的几何判据**）时走
    `intersect_line_line`，否则回落 `curve2d_intersections`。OCCT 的
    `Geom2dAPI_InterCurveCurve::Init`（`Geom2dAPI_InterCurveCurve.cxx:54-69`）只有一步：
    `Geom2dInt_GInter(Geom2dAdaptor_Curve(C1), Geom2dAdaptor_Curve(C2), Tol, Tol)`。
  - `crates/occt-geom2d/src/curve_ops.rs` 的 `curve2d_intersections` 把
    `Extrema_ExtCC2d` 的极值对当交点（`distance <= tol` + 中点 + `max(tol,1e-6)` 去重）。
    OCCT 的 `Extrema_ExtCC2d` 只返回极值，从不比较距离与容差；"intersection = 零距离极值"
    这条规则在 OCCT 里不存在。
- 是否在 live 路径：`intersect_curves` **是**——`IntPatch_Intersection::FUN_PL_Intersection`
  （`intpatch_pl_intersection.rs:362`，对应 `IntPatch_Intersection.cxx:877` 的
  `Geom2dAPI_InterCurveCurve ICC(C1Prj2d, C2Prj2d, 1.0e-7)`）；`curve2d_intersections`
  修完后**无生产调用方**。
- 修法（同分支）：
  - `intersect_curves` 改为 `Geom2dIntGInter::perform_curves(a, b, tol, tol)`（`ComputeDomain`
    取曲线自身 `FirstParameter/LastParameter`，对应 `Geom2dAdaptor_Curve` 的范围），
    `!is_done()` 返回空（`cxx:87-95` 的 `NbPoints()`），再按 1-based `Point(i)` 取
    `ParamOnFirst`/`ParamOnSecond`/`Value`；删除 `curve_as_line`/`param_on_line` 两个自创助手。
  - `curve2d_intersections` 及其助手 `push_intersection2d` / `Analytic2d` / `analytic_kind2d` /
    `conic_of2d` / `param_on_curve2d` / `analytic_intersections2d` **整块删除**（无 OCCT 对应件、
    无调用方）；`ExtremaExtCC2d` 保留给它的真实调用方。
  - `geom2d_api::intersect_circle_line` / `intersect_circle_circle` 改走
    `IntAna2d_AnaIntersection::perform_lin_circ` / `perform_circ_circ`
    （`IntAna2d_AnaIntersection_3.cxx:27-107` / `_2.cxx:23-211`），删除手写的
    `|w+t·d|²=r²` 与根轴公式及硬编码 `1e-12`/`1e-15` 阈值。
  - **同时修掉一处 0-based 越界**：`IntRes2d_Intersection::Point(n)` 是 1-based
    （`Intersection.lxx:58-65`），`pave_de.rs` 与 `Geom2dIntGInter::point` 的调用方必须从 1 起。
    `pave_de.rs:157-166` 原来写 `for i in 0..nb_points()`，遇到任何真实交点都会整型下溢；
    该批实例交点数为 0 故一直未暴露。
- 门禁（2026-12-05）：`cargo check --workspace --all-targets` 0 error；`occt-geom2d`
  全部 **72/72**；`occt-topo --lib` **972/0**；`pave_filler_gates` **5/5**；
  `step_obj_gates` **4/4**（86.99s）；`export_data_obj` 15/15 与基线逐字相同。

## 抽样核实为忠实的区域（无自创判据）

- `bop_tools_set.rs:107-123`（退化边跳过、INTERNAL 存两次）与 `bop_same_domain_faces.rs:279-304`
  （planar-bounded 快捷、`aFaceToParent` 传播、代表选取）对齐 `BOPAlgo_Builder_2.cxx:562-925`。
- `bop_classify_occt.rs`（AABB 取代 `BOPTools_BoxTree`）、`bop_connexity_faces.rs`（`MakeConnexityBlock`）、
  `bop_pair_sd.rs`（`PairOfShapeBoolean`/`VFI` 串行化）属**已登记**等价替换（模块头均写明）。
- `bop_cells.rs`（`BOPAlgo_CellsBuilder` 索引/`FindParts`）、`bop_pair_selector.rs`、`bop_box2d_tree.rs`、
  `bop_aabb_faces.rs`、`builder_face_occt.rs` 未见自创判据。
