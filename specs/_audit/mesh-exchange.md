# 网格化 / 数据交换 移植忠实度审查（2026-09-20）

> **文件/行号口径（2026-10-20）**：本报告的路径与物理行号是 2026-09-20 基线的记录。其中 `node_insertion.rs`、`incremental_mesh/discret_root.rs`、`edge_discret.rs`、`range_splitter/param_set.rs`、`step/read_geometry.rs` 已被 T-192 拆成模块目录、`brepmesh.rs` 已整文件删除（发现 10），T-195 又删除了自创诊断 writer —— 复核时按 `_index.md` §0 的**表 A / 表 B** 定位子文件与符号现址，删除清单同处。

## 结论摘要

范围：`crates/occt-topo/src/meshing/**`、`brepmesh.rs`、`wireframe.rs`、`shape_mesh.rs`、`mesh*.rs`、`step/**`、`iges/**`、`brep_exchange.rs`、`gltf.rs`、`vrml.rs`、`brep_bnd_lib.rs`、`geom_bnd_lib_*.rs`、`brep_uv_bounds.rs`、`occt-core/src/io/{obj,ply,stl}.rs`。**只读，未改任何源码。**

**live 路径**：四道门禁全走 `brep_exchange::brep_to_obj` → `export_mesh` → `IncrementalMesh::from_deflection`（`brep_exchange.rs:88-97`）。实测本轮 `export_data_obj` 与 OCCT 基线（`data/_occ_ref_export.tcl`：`incmesh s lin -angular 20`，`lin = maxComp(bbox)*0.001*4`）。**订正（2026-10-15，P010 轮实测）**：本目标的门禁基线以 `docs/goals/drift-and-gap-autofix/notes/T002-gate-baseline.md` 的冻结表为准，本轮重跑逐位一致——Cube 24/12、Cone 195/301、Cylinder 146/140、Sphere 642/1244、Torus 1369/2592、HoledPlate 180/128、linkrods 3494/5078、rev 104/92、**screw 601/792**、**Shape-1 3335/4328**、**Shape-2 3081/4744**、Shape 6150/11372 ⇒ 相对 OCCT 参考当前只剩 screw 差 1/2、Shape-1 差 8/8、Shape-2 差 17/34（本段早前记的 600/790 与"仅 Shape 差 1/2"是更早一次参考口径下的读数；`data/occ-*.obj` 里这三个文件同样不是当前基线）。⇒ **活的 Delaunay 管线仍高度对齐**，高危集中在**回退路径 / 类型判定 / 边参数推导 / UV 域推导**。

- **自创** 15 ｜ **等价替换未登记** 8 ｜ **已登记（备案）** 6
- **最高危**：`step/format.rs:114` `classify_curve` —— OCCT 的 `StepToTopoDS_TranslateEdge` **没有任何曲线族判定**，族由 STEP 实体类型经 `StepToGeom::MakeCurve` 固定；本端口用 6 点二阶差分猜族，读+写两侧共用。
- **次危（live 未登记）**：`meshing/model_healer.rs:279-290` `adjustSamePoints` 退化支路左右端接反。

> **2026-10-06 补记（§9.588、§9.590–§9.604、§9.614–§9.623）**：本报告是 2026-09-20 基线，此后多条已落地忠实件，逐条处置见各发现末尾的"处置"行。要点：① 本报告"最高危"的 `step/format.rs:114` `classify_curve` **已整体删除**（T-39），写侧改按 `GeomToStep_MakeCurve.cxx:50-104` 的 `IsKind` 顺序、读侧按实体类型分派；② `meshing/range_splitter/param_set/surface_type.rs` 的 `mesh_surface_type`（拆分前 `param_set.rs::classify_surface`，发现 9）已改为 `GeomAdaptor_Surface::Load` 精确类判定（T-60）；③ `face_to_triangles` 的 UV 栅格（发现 3）、`face_uv_bounds` 的 9 点采样（发现 8）与 `brepmesh` 的 legacy 四叉树（发现 10，含发现 4 的耳切/桥洞）**已全部删除**（A13/A23/A18/A19，2026-10-12；见各发现末尾的新处置行）；④ **新增** `meshing/model_builder/wire_builder.rs::add_wire` 的 OCCT 无桩"整链面积反转"已删除并新增 `pcurve_and_range`（发现 5c）；⑤ **2026-10-07 三轮**：发现 15 的 **STEP 写侧已修** —— 曲面 6×6 采样重拟换成面自身的真极点/结点/权重导出，属性顺序对齐 `GeomToStep_MakeBSplineSurfaceWithKnots.cxx:150-163`（见发现 15 的处置行）。

> **2026-10-07 补记（发现 19）**：OBJ/STL/PLY 写出**漏移植 `RWMesh_FaceIterator::TriangleOriented`** 的 REVERSED 面翻转（`RWMesh_FaceIterator.hxx` 的 `(1,2,3)->(1,3,2)`），1778 面的 T0M 里 616 个 REVERSED 面**全部反绕**（同向内部边 9376 vs 基线 0、签名体积低 26.6%），背面剔除下即表现为「网格缺面」——已修（见发现 19），T0M 恢复到同向内部边 0、体积差 0.04%。余项 19b（相邻面共享边的 T 型接点）同轮定位到 STEP 读入侧：`ShapeFix_Shape` 的共享 `ShapeBuild_ReShape` 被端口开关 `OCCT_SHARED_HEAL` 关掉，邻面留下几何重合的第二条 `TopoDS_Edge` ⇒ 两侧独立离散 —— 已修（删开关，见发现 19b），T0M 开放边 3643→250（基线 4）。

> **2026-10-12 补记（A13/A18/A19/A23 结项后复测）**：回退网格器整族删除（`brepmesh` legacy 四叉树、`wireframe` UV 栅格与耳切/桥洞、`face_discret` `interior_grid`、`WIREFRAME_FALLBACK_RATIO_MAX`），并把细化上限改回 OCCT 值 `A_ITERATIONS_NB = 11`、`uv_bounds` void 兜底改 `(0,0,0,0)`（`BRepTools.cxx:76-79`）后复测：`step_obj_gates` **4/4**、`occt-topo --lib` **1276/0**、`--tests` **1343/0（含 lib，13 套件）**、全目标 `cargo test` **1345/0（14 目标，含 doctest 2）**、`export_data_obj` 16/16、`-- data/occ` 8/8、逐面 UV 栅格回退计数 **0**。三个大模型的三角数相对本报告 §9.626 读数**上移**（面积比仍 1.0000~1.0042，容差未改）：

| 模型 | 三角数 ours/occ（旧 → 新） | 顶点 ours/occ | 面积 ours/occ（比） |
|---|---|---|---|
| T0M | 67526 → **73150** / 67366 | 63522 / 60548 | 192668.27 / 192658.64（1.0001） |
| acs10 | 46544 → **47196** / 46558 | 37606 / 37296 | 271232.13 / 271219.68（1.0000） |
| TDB | 79912 → **81721** / 79977 | 74792 / 73544 | 235866.32 / 234884.51（1.0042） |

> 上表三行已被 **2026-10-13 补记**取代（T0M 67424 / 67366、acs10 46538 / 46558、TDB 79926 / 79977，面积比全 1.0000）；保留原读数以记录改判过程。

**归因实测（A/B 对跑，非推断）**：把 `A_ITERATIONS_NB` 临时改回旧值 `4` 重跑 `step_obj_gates`，acs10/TDB 与 `11` 时逐字节相同、T0M 仅 73162 vs 73150（+0.02%）⇒ **细化上限不是增量来源**；增量来自原先走 UV 栅格兜底、现在按 OCCT 走 Delaunay 的那批面（它们本来就该被网格化）。**新余项（未修，本轮到此为止）**：同等偏转下端口的 Delaunay 插点仍比 OCCT 密 4~9%，即 `BRepMesh_DelaunayDeflectionControlMeshAlgo` 的 `checkAndAdd` → `addInternalNodes`/`BRepMesh_Delaun::AddVertices` 的最小边长与 `isFirstChange` 判据，以及 `BRepMesh_NodeInsertionMeshAlgo` 的参数化密度分支尚缺；`tests/common/mod.rs` 的 T0M/acs10/TDB 注释已同步本轮实测值。

> **2026-10-13 补记（缝边 pcurve 注册修正后复测）**：上一条把 TDB 的 `79912 → 81721` 归给「原先走 UV 栅格兜底的面改走 Delaunay」，并把余项归给 Delaunay 插点密度。本日按 OCCT 控制流复核后**改判**：`meshing/node_insertion/build.rs::init_data_structure`（拆分前 `meshing/node_insertion.rs`）建链时只按 `CheckOrder` 槽位取**一条** pcurve，而 OCCT 用边的**全部** pcurve 表示（`BRep_Tool::CurveOnSurface` 的各 slot）；锥面缝另需按 `FirstParameter()` 交换（`BRepMesh_ModelHealer` 的 `splitConeSeam`，`FirstParameter` 在 `-Precision::INFINITE` 处求值）。接线后（提交 `bc7249fa`）TDB 三角 `81721 → 79926`（OCCT 79977，Δ −51）、面积比 `1.0042 → 1.0000`，逐面配对 2050 面与 OCCT 逐位相同，OCCT 未成网格的 12 面在端口同样为 0。**故「插点密 4~9%」这一余项判定作废**：它量到的主要是缝边重复注册。复测（2026-10-13）八模型面积比全 1.0000（motoc 逐位一致），缺口是双向小量：

| 模型 | occ 三角 | ours 三角 | Δf | 面积比 |
|---|---|---|---|---|
| motoc | 13944 | 13944 | 0 | 1.0000 |
| a3n00 | 12466 | 12442 | −24 | 1.0000 |
| acs10 | 46558 | 46538 | −20 | 1.0000 |
| ATU01038 | 22586 | 22554 | −32 | 1.0000 |
| bottom | 23557 | 23552 | −5 | 1.0000 |
| top | 22800 | 22770 | −30 | 1.0000 |
| T0M | 67366 | 67424 | +58 | 1.0000 |
| TDB | 79977 | 79926 | −51 | 1.0000 |

**同轮口径提示（不要拿探针总量当日面级基线）**：同一条 `occt_probe --facestats 2.45132 0.349066` 在 TDB 上给出 `72683 / 78464`，而冻结参考 `data/occ/occ-TDB.obj` 是 `73544 / 79977`、端口是 `73516 / 79926`。三种读数的差异来自**测量配置**而非网格器不确定性：探针用 `STEPControl_Reader` 直读（`TransferRoots` + `OneShape`），冻结参考的产出者未在本仓库留痕（`data/_occ_ref_export.tcl` 的 addendum 已记），同一命令在同一二进制上三次复跑输出逐字节相同（SHA256 相同），同一偏转下连跑两次 `incmesh` 亦逐位相同 —— 即 OCCT 侧是确定性的。要用探针做面级预言机，必须先钉住与参考同源的读取+参数组合；否则只能以冻结 OBJ 的聚合口径为规格。

> **2026-10-16 补记（P024..P026 与 T999 冻结 HEAD `fbd59532` 复测）**：上一条的八模型读数**当轮成立**，但 `T0M`/`TDB` 两行此后随 10-15～10-16 各包在共享求交 / 极值 / 根求解路径上的忠实化发生位移，本日按实测订正（读数 `.target-gate/t157/gates-raw.txt`，同一二进制复跑与 `.target-gate/t156/gates-raw.txt` 逐位相同）：`T0M` 三角 `67424 → 66897`（OCCT 67366，面积比 `1.0000 → 1.0017`）、`TDB` `79926 → 79994`（OCCT 79977，面积比 `1.0000 → 1.0015`）；同表其余六行未变（`acs10` 46538、`a3n00` 12442、`ATU01038` 22554、`bottom` 23550、`top` 22770、`motoc` 13944 逐位一致）。23 个面积比现为 20 个 `1.0000` + `Shape-2` `0.9999`；各模型 `area_tol` 是登记值、本卡未改 ⇒ **无门禁放宽**。位移方向对 T0M 是离 OCCT 更远（−58 → −469 面），与 `tests/common/mod.rs` 记的「T0M 仍缺面类、密度 < 1」一致，登记为旁支、不调参对齐；`~/.cursor/projects/d-source-repos-dogs/canvases/occt-code-review-status.canvas.tsx` 2.3 的 PARITY 表、`crates/occt-topo/tests/common/mod.rs` 的 T0M/TDB 注释与 `specs/_audit/_index.md` A13 段已同步本读数。

## 发现

**1｜`step/format.rs:114-144` 采样分类器决定曲线族（读+写共用）｜自创**
`:121` `let n = 6;` ／ `:132` `if (max_d2 - min_d2) / max_d2 < 0.02 {`。live **是**（读 `step/read_geometry.rs:573`、写 `step/format.rs:670`/`step/write_context.rs:157` —— 均为拆分前读数；`read_geometry.rs` 现为 `read_geometry/{mod,shape_analysis,curves,parse,srrwt,srr_composer,step_file,assembly,roundtrip}` 目录）。OCCT `StepToGeom/StepToGeom.cxx:1335` `if (SC->IsKind(STANDARD_TYPE(StepGeom_Line)))`…`:1343`；写侧 `GeomToStep/GeomToStep_MakeCurve.cxx:54` —— `6`/`1e-9`/`0.02` 在任何 `.cxx` 中都不存在。影响**是**（四道门禁）；注释已自承近圆椭圆误判为圆（`step/read_geometry.rs:552-556`，ATU01038 端点错位 7.65e-2；该注释已随 T-39 删除）。建议：改用 `occt_geom::Curve` 真实类型标签（`StepToGeom.cxx:1335-1349`），或标「未移植」。

**处置（✅ 已修：T-39，2026-09-20）**：`classify_curve`/`CurveKind` 采样族（`6` 点二阶差分 + `0.02` 阈值）**整体删除**；写侧 `step/write_context.rs::emit_curve_entity` 改按 `GeomToStep_MakeCurve.cxx:50-104` 的 `IsKind` 顺序（line→circ→ellipse→hyperbola→parabola→trimmed 基曲线递归→兜底），读侧按 STEP 实体类型经 `StepToGeom::MakeCurve` 分派；未识别曲线按 `MakeCurve.cxx:100-103` 的 `done=false` 写空句柄（T-71）。来源：`step/format.rs` 现有符号（无 `classify_curve`）。

**2｜`brep_exchange.rs:56-98` `deflection` 被 bbox 相对 Prs3d 偏转顶掉 + 三级静默回退｜未登记**
`:87` `let lin = prs3d_get_deflection(shape, deflection);`；`:96-97` `.or_else(|| brepmesh::incremental_mesh(...))` / `.unwrap_or_else(|| shape_mesh::mesh_shape(...))`。live **是**（门禁出口）。数值对得上 `Prs3d.hxx:71` + `Prs3d_Drawer.cxx:95-96`，但**所引 RWObj 链路不存在**：`RWObj_CafWriter` 不网格化，`RWMesh_FaceIterator.cxx:87` `myPolyTriang = BRep_Tool::Triangulation(...)`；相对偏转属显示管线 `StdPrs_ToolTriangulatedShape.cxx:170`；空三角化是**跳过**（`RWMesh_FaceIterator.cxx:89`），不换算法。影响**是**，`brep_to_obj(shape, 0.1)` 的 `0.1` **从不生效**（仅 void-bbox 兜底），密度由包围盒推出。建议：删 `:96-97` 两级回退；形参改名 `maximal_chordial_deviation`，同步 `export_data_obj.rs:88`、`tests/step_obj_gates.rs`（R9 前名 `tests/step_obj_parity.rs`，行号已漂移）的注释。

**处置（✅ 已修：T-53，2026-09-20）**：`:96-97` 的两级静默回退（`.or_else(incremental_mesh)` / `.unwrap_or_else(shape_mesh::mesh_shape)`）已删除——失败即空网格、显式可观测；形参在 7 个对外函数与 `prs3d_get_deflection` 中统一改名 `maximal_chordial_deviation`（`brep_exchange.rs:56,79,116`），三处注释写清它只是 drawer 的 `MaximalChordialDeviation`（仅 void/无界盒生效），真正密度来自 `Prs3d::GetDeflection`。

**3｜`wireframe.rs:392-448` 曲面面片用「偏转取整 UV 栅格 + 64 硬上限」替代 Delaunay｜自创**
`:407-408` `let nu = ((du / def).ceil() as usize + 1).clamp(3, 64);`（`nv` 同）。live **是**（`brep_tools.rs:75`、`brep_exchange.rs:97`、`shape_mesh.rs:29`；`mesh_shape` 的 gltf/vrml/hlr/render_svg/viz_scene/geometry_query/shape_metrics/brep_scene 调用者无条件吃它）。OCCT **未找到**：曲面只走 `MeshAlgoFactory::GetAlgo`（`BRepMesh_MeshAlgoFactory.cxx:60-117`）；`GeomTool::CellsCount`（`BRepMesh_GeomTool.cxx:465-512`）算 Delaunay **内部栅格密度**，无 64 上限。影响**是**，触发即整形状换三角化器（`step_obj_area` 的 4~5% 容差即为此设）。建议：删该分支（只留平面精确 + Delaunay），或按 `BRepMesh_GeomTool.cxx:465-512` 移植。

**处置（⏳ 仍未修；行号已漂移）**：2026-10-06 复核，`wireframe.rs` 的 UV 栅格分支仍在，物理行号为 `:423`（`face_uv_bounds(f, surface.as_ref())`）/`:431-432`（`nu`/`nv` 的 `clamp(3, 64)`），不是本报告写的 `:407-408`。§9.598/§9.604 的 motoc 环带修复**未触及**此分支（那是 `wire_builder.rs` 的 pcurve 参数域问题，见发现 5c），本项仍被 A13/A18/T-69 阻塞。

**处置（✅ 已修：A13，2026-10-12）**：该 UV 栅格分支（`nu`/`nv` 的 `clamp(3, 64)` 取整栅格）**已随 `wireframe::face_to_triangles` 的改写整体删除**——`face_to_triangles` 现只调 `IncrementalMesh::discretize_face`（`BRepMesh_FaceDiscret` → `BRepMesh_Delaun`），失败面保持空网格 / `IMeshData_Failure`（`BRepMesh_BaseMeshAlgo.cxx:40-62`），不再有第二个三角化器。本项与 A13/A18/A19 同批结项。

**处置续（✅ 已修：参数链，2026-10-13）**：`discretize_face`（`incremental_mesh/discret_root/discretize.rs:42`；拆分前 `incremental_mesh/discret_root.rs:1560`）此前**只改 `params.deflection`**、不跑 `initParameters`，且 `build_shape_mesh` 内部的边界/治愈/预处理/三角化（`prepare_model_boundaries` → `discretize_pcurves`/`compute_wire_deflection`/`compute_face_deflection`/`DelaunayNodeInsertionMeshAlgo`）读的是 **`self.parameters` 的默认值**（`deflection=0.001`、`deflection_interior=-1`、`min_size=-1`、`angle_interior=-1`），而同一次调用里 `ModelBuilder::build_model` 用的是局部 `params`（调用方偏转）——**一次管线两套参数**。OCCT 无此形态：`BRepMesh_IncrementalMesh` 构造 → `Perform` → `initParameters()` 一次（`BRepMesh_IncrementalMesh.cxx:86`），随后整条 `IMeshTools_Context` 链共用同一 `myParameters`（`:90-91`）。现改为局部 `params` 跑到 `initParameters`，`build_model` 与该参数集**同一个** driver（同本文件 `build_boundary_model` 的写法）驱动 `build_shape_mesh`；`&mut self` 收窄为 `&self`，不再回写 `self.parameters`。旧形态把 `deflection_interior=-1` 喂给分片器，节点栅格被"防颗粒过滤"反向放大（同 `occt_probe.cpp:1753-1772` 的 T-119 记录），故 `shape_volume` 一直读到**偏密**网格（`bop_curved` 球体读值 4.1888 ≈ 解析值，掩盖了真实偏转精度）。门禁：`occt-topo` 全目标 `cargo test` 1345/0（14 目标，含 `step_obj_gates` 4/4）、`export_data_obj` 15/15、`data/output/*.obj` 与 `data/occ-*.obj` 逐字段未变（OBJ 出口走 `IncrementalMesh::perform`，本就单参数集，故 A13 的 `step_obj_area` 容差无需动）。

**同批：`bop_curved::tests::sphere_inside_box_common_volume` 的体积门禁改为网格无关**（`bop_curved/mod.rs:99`；该测试与其 `bop_curved` 网格/体素引擎已删除（调度摘除见 T-41，模块文件移除见 `e77be18e`），路径不再存在，本条为当时记录）。原 `< 0.05`（1.2%）在偏转 0.01、R=1 上**OCCT 自己也达不到**：`occt_probe ...\data\Sphere.step --mesh 0.01 0.5` 对 R=5 球给 `meshvol=522.0933`（解析 523.5988），即内接面片缺额 `k·deflection/R` 的 `k=1.44` > 1.2（同 probe `--mesh 0.1` 给 `k=1.34`，故 `k∈[1.34,1.44]`）。该测试先前的通过纯属上述参数缺失造成的网格放大，不是布尔收敛的证据。现断言：① Common 的 `shape_volume` 必须**等于**源球的 `shape_volume`（同偏转同三角化，直接测"Common = 球面本身"）；② 对解析体积缺额 `< 1.5·deflection/R·V`（`k=1.5` 是 OCCT 实测 1.44 留 4% 余量，非按端口读数拟合）。

**4｜`wireframe.rs:257-380` 平面面片用「质心角度排序 + 耳切 + 最近点对桥洞」｜自创**
`:297-304` `let order = |l: &mut Vec<GpPnt>| { l.sort_by(|p,q| { /* atan2 around centroid */ }); };`；另 `:317` `ear_clip`、`:352` `bridge_holes`。live **是**（平面面片主路径）。OCCT **未找到**：「按质心角度排序」只在凸边界等价，凹边界会跨面自交；OCCT 用**约束 Delaunay**（`BRepMesh_DelaunayBaseMeshAlgo.cxx` + `BRepMesh_Delaun.cxx`）。影响**是**（`step_obj_area`、HoledPlate/OffsetPlaneHoleEdge）。建议：把边界链作为约束边交给 `meshing::delaun::Delaun`。同类（✅ 已清：A19 余项，2026-10-12）：`face_discret.rs` `interior_grid`（`nu=(du/def).ceil()+1` + `4096` 预算 + `scale=(budget/(nu*nv)).sqrt()`）整体删除、`triangulator.rs` `MAX_REFINE_PASSES = 4 → A_ITERATIONS_NB = 11`（OCCT `BRepMesh_DelaunayDeflectionControlMeshAlgo.hxx:85` `aIterationsNb = 11`）、`brep_tools::uv_bounds` void 兜底改 `0,0,0,0`（`BRepTools.cxx:76-79`）；`fast_discret.rs` `weld_tol = deflection*0.01` 尚存（OCCT 8.0 `BRepMesh_FastDiscret.hxx:19-27` 只剩 deprecated typedef，该模块无 OCCT 类对应）。

**处置（✅ 已删除：A18，2026-10-12）**：质心角度排序 + `ear_clip` + `bridge_holes`（`wireframe::planar_polygon_triangulate`）**整体删除**（含 `orient3`/`is_convex`/`point_in_triangle_2d`，−288 行），平面面片现与曲面同走约束 Delaunay（`IncrementalMesh` → `BRepMesh_FaceDiscret` + `BRepMesh_Delaun`）；其唯一调用方 `brepmesh::planar_face_mesh` 随 `brepmesh.rs` 一并删除（发现 10）。同类 ✅ 已清（A19 余项，2026-10-12）：`face_discret.rs` 的 `interior_grid`（`FaceDiscret::discretize_face` 现只回边界）、`triangulator.rs` 的 `MAX_REFINE_PASSES → A_ITERATIONS_NB = 11`、`brep_tools::uv_bounds` void 兜底 `(0,1,0,1) → (0,0,0,0)`。

**5｜`incremental_mesh/discret_root.rs:369,460-467` `WIREFRAME_FALLBACK_RATIO_MAX = 0.10` 整形状换算法｜自创**（行号为拆分前读数）
> **现址（2026-10-20）**：`discret_root.rs` 现为 `incremental_mesh/discret_root/{mod,perform,boundary_model,self_intersect,amplify,discretize_pcurves,uv_polygon,discretize,traits}.rs`；该阈值已于 T-55 删除（`rg WIREFRAME_FALLBACK_RATIO_MAX crates` 零命中），故本条只剩历史读数。
`:369` `const WIREFRAME_FALLBACK_RATIO_MAX: f64 = 0.10;` → `:462-466` 超限 `return Err`，`perform:210` 整体转 UV 栅格（发现 3）。live **是**（均为拆分前读数）。OCCT **未找到**：`BRepMesh_IncrementalMesh::Perform` 无失败率阈值；单面失败只置 `IMeshData_Failure`，其余面照常（`BRepMesh_BaseMeshAlgo.cxx:52-59`）。影响**是**。建议：删阈值，逐面标记失败。
**处置**：阈值已删（T-55，2026-09-20）。**逐面 UV 栅格回退（`wireframe_face_triangulation`，`incremental_mesh/discret_root.rs:539`）仍在**（拆分前读数；该回退在 2026-10-12 的 A13/A18/A19 批已整体删除，见发现 3 的处置续）：T-69 第 1 轮（第 41 轮）实测 T0M 有 166 面走它；其中"单闭合边 loop 的管面"在 OCCT 参考 `data/occ-ref/T0M.obj` 里也没有网格（参考逐面写顶点不去重：20958/51160 条重复 `v`；失败管顶圆按半径 9.75±0.01 数只出现一次且只被一个圆盘盖面使用），但同日删该回退的实测被 `step_obj_parity` **13/14** 挡下（T0M `min[2]` 短 0.33，参考另覆盖 `(−0,−11.823,−424.742)`）⇒ 还有一类失败面 OCCT 会网格化；先补该类控制流，再删回退。

**处置续（✅ 已修：A13，2026-10-12）**：上面那类"失败面 OCCT 会网格化"的控制流已由 shhealing 移植（T-68/T-69：`fix_lacking_all` 重复闭合边、`wire_fix/*`、`ShapeFix_Face`、`shape_natural_bound`、`mesh_to_brep` 退化三角守卫）补齐，**逐面 UV 栅格回退 `wireframe_face_triangulation` 已整体删除**；本轮 `export_data_obj`（`MBDIAG=1`）15/15 + `-- data/occ` 8/8、回退计数 **0**，`step_obj_parity` 14/14 未被挡下。（本行 9.626 的旧读数已过时；A13/A18/A19/A23 整批结项后的复测三角数见文首 **2026-10-12 补记**。）

**5b｜`delaun/polygon_meshing.rs:346-375` `decomposeSimplePolygon` 自造「先删三角形再 AddElement」｜自创（未登记）**
`:348` `if self.mesh_data.elements_connected_to(id).extent() < 2 { continue; }`；`:362-365` `if element.link_at(k).abs() == id && (element.link_at(k) > 0) == is_forward { ... self.delete_triangle(elem_id, &mut loop_edges);`。live **是**（`Delaun` 内部，所有面）。OCCT `BRepMesh_Delaun.cxx:2259-2274` 直接 `AddLink(...)`+`addTriangle(...)`，**无任何删除**；OCCT 在此退化为第三条连接时 `BRepMesh_PairOfIndex.hxx:41` 抛 `Standard_OutOfRange`，被 `BRepMesh_BaseMeshAlgo.cxx:62` 空 catch 吞掉 ⇒ OCCT 该面**没有三角形**。影响**是**，OCCT 不生成三角网的面本端口删邻三角形后继续建网（为避免 `delaun_types.rs:470` 的 append panic 打的补丁）。建议：让该面失败置 `IMeshData_Failure`（不要改网格）。

**5c｜`meshing/model_builder/wire_builder.rs::add_wire` 的「按有向面积整链反转」OCCT 没有｜✅ 已删除（§9.598 / §9.604）**
`add_wire`（`crates/occt-topo/src/meshing/model_builder/wire_builder.rs:39`）曾按整条 wire 的有向面积（`chain_area`）决定是否整体反向——OCCT 无此动作，且 `chain_area()` 在"含圆弧边的单 wire 面"上会退化到 0 而**误触发**。`chain_area` 已**整体删除**（2026-10-06 复核：`crates/occt-topo/src` 内已无该符号）。取而代之新增 `pcurve_and_range`（`wire_builder.rs:18`），pcurve 参数域取 **COS（CurveOnSurface）表示的范围**而不是边的 3D 范围——等价于 `BRep_Tool::CurveOnSurface(edge, face, f, l)`（`BRep_Tool.cxx:327-361`，`:353` 为 `Range`）与 `ShapeAnalysis_Edge::PCurve`（`ShapeAnalysis_Edge.cxx:192-208`）；共 **5 处** pcurve 消费者改调它（`wire_builder.rs:90,257,276,382,485`）。OCCT 侧对照：`BRepMesh_ShapeVisitor.cxx:99-134`（`:103` 写 pcurve）、`ShapeExtend_WireData.cxx:583-588`、`ShapeAnalysis_Wire.cxx:593-651`、`ShapeBuild_Edge.cxx:206-334`；排序侧见 `crates/occt-topo/src/meshing/wire_order.rs`。
- 实证：`output/motoc.obj` 三角数 **13944** == `data/occ/occ-motoc.obj` 三角数 13944；223 面逐面配对 `|dt| >= 2` 的配对 **0**；逐面 `maxcoord` 偏差 > 0.01 的面 **4 → 0**（配对脚本 `.target-gate/t106/pair.ps1`，参考读数 `.target-gate/t106/port_fstats.txt` 与 `tmp_t106_occ_facestats.txt`）。见 §9.598 / §9.604。

**6｜`step/read_geometry.rs:508-604` 边参数用 1e-3 顶点距离替代 `V1.IsSame(V2)` 拓扑判据｜自创**（行号为拆分前读数）
> **现址（2026-10-20）**：`edge_params_for_curve` 在 `step/read_geometry/curves.rs:64`（两次 `shape_analysis_project` 在 `:66-67`），`ProjectAct` 在 `step/read_geometry/shape_analysis.rs:52`；本条的 `1e-3` 判据已随 T-56 删除（见下方处置）。
`:516` `const PRECI: f64 = 1e-3;` ／ `:522` `if p1.distance(p2) < PRECI {`；另 `:618-622` `CurveKind::Other => { ... (0.0, 1.0) }`。live **是**。OCCT `StepToTopoDS_TranslateEdge.cxx:438` `if (V1.IsSame(V2))`；`:443` `temp1 = sac.Project(C1, pnt1, preci, pproj, U1, false);`；`ShapeAnalysis_Curve.cxx:376-377` `case GeomAbs_Hyperbola:` → `ElCLib::Parameter(...)`。影响**是**：①任何两端点距离 <1e-3 的有界非周期曲线（B-spline/Bezier/trimmed）整条结点域被当边域并跳过 Project；②`HYPERBOLA`（`occt-geom/src/hyperbola.rs:17` first/last = ±inf）边域落到 `(0,1)`。建议：改判顶点同一性，补 `ElCLib` 精确臂（`ShapeAnalysis_Curve.cxx:376-400`）。

**处置（✅ 已修：T-56，2026-09-20）**：`edge_params_for_curve`（拆分前 `read_geometry.rs:625`，现 `step/read_geometry/curves.rs:64`）的三个自创回退（端点距捷径、脱靶退回整条结点域、`classify_curve` 采样族）**全部删除**，现为 `curves.rs:66-67` 的两次 `shape_analysis_project`（= `StepToTopoDS_TranslateEdge.cxx:442-444` 的两次 `Project`），已无 `p1.distance(p2) < PRECI` 判据；`ProjectAct` 的 Circle/Ellipse/Parabola/Hyperbola/Line 精确臂按 `ShapeAnalysis_Curve.cxx:355-477` 补齐；`V1.IsSame(V2)`→`GetCartesianPoints`（`TranslateEdge.cxx:437-441`）已补。根因（`extrema_pc` 直线臂参数系平移，A29）同批修复。

**6b｜`meshing/model_healer.rs:279-290` `adjustSamePoints` 退化支路左右端接反｜自创（未登记）**
`:279` `if curr_prev_side == curr_next_side {`；`:285-286` `set_pcurve_end(..., curr_prev_side, prev_val)` / `set_pcurve_end(..., other_curr_side, other_next_val)`。live **是**（`incremental_mesh/discret_root.rs:348,587` —— 拆分前读数；`discret_root.rs` 现为 `discret_root/` 目录，端点吸附实现现于 `meshing/model_healer.rs:370 set_pcurve_end`）。OCCT `BRepMesh_ModelHealer.cxx:491-512` `if (aPrevSqDist - aNextSqDist > gp::Resolution()) { adjustSamePoints(aCurrNextUV, aNextUV, aCurrPrevUV, aPrevUV, ...) } else { adjustSamePoints(aCurrPrevUV, aPrevUV, aCurrNextUV, aNextUV, ...) }` + `hxx:143-151`（两支都是「共享端 ← next 值，另一端 ← prev 值」）；本端口连 `aPrevSqDist - aNextSqDist` 判定都丢了。影响**是**，pcurve 端点吸附到不同邻居 ⇒ `AddNode` 焊接点与闭合边不同。建议：逐行对齐 `BRepMesh_ModelHealer.cxx:491-512` + `hxx:143-151`。

**处置（✅ 已修：T-57，2026-09-20）**：`connect_closest_points`（`model_healer.rs:225`）已按 `BRepMesh_ModelHealer.cxx:491-512` 的两支重写（判据 `sq_prev - sq_next > gp::Resolution()`），并新增忠实 `adjust_same_points`（`model_healer.rs:326`，`hxx:134-152` 的端点翻转 + `closestPoint` 重算）；两个比较器改用平方距离与严格 `<`/`gp::Resolution()` 判据。

**7｜`step/read_geometry.rs:740-760` 采样圆回退（3 点外心 + 点积 atan2）取代 `Project`｜自创**（行号为拆分前读数）
> **现址（2026-10-20）**：该回退已随 T-56 整体删除（见下方处置行）；现 `read_geometry/curves.rs` + `read_geometry/shape_analysis.rs:52` 走 `shape_analysis_project` 的 `ElCLib` 精确臂。
`:748` `let pa = curve.d0(lo);` ／ `:751` `let center = circle_center3(&pa, &pb, &pc).unwrap_or_else(GpPnt::zero);`。live **是**（`step/read_geometry.rs:583` `CurveKind::Circle` —— 拆分前读数，脚本行已随 T-56 删除；在发现 1 把周期 B-spline/近圆椭圆判成 Circle 时可达）。OCCT `ShapeAnalysis_Curve.cxx:160` `GeomAdaptor_Curve GAC(C3D, uMin, uMax);` / `:200` `return ProjectAct(GAC, P3D, preci, proj, param);`。影响**是**。建议：全走 `shape_analysis_project`（已有），或移植 `ElCLib::CircleParameter` + `AdjustPeriodic`。

**处置（✅ 已修：随 T-56，见发现 6 的处置）**：采样圆回退（三点外心 + `atan2`）已随 `edge_params_for_curve` 的重写删除，`ProjectAct` 的 Circle 臂走 `ElCLib` 精确参数；`step/read_geometry.rs` 内不再有该回退符号。

**8｜`wireframe.rs:462-599` `face_uv_bounds` 用 9 点 pcurve 采样代替精确 2D 包围盒｜自创**
`:502-503` `for k in 0..=8 { let t = a0 + (a1 - a0) * k as f64 / 8.0;`；另 `:553` `if cu_span > 1e-9 {`、`:567` `if cu_max - cu_min >= u_period - 1e-6 {`。live **是**（`brepmesh.rs:115`（已删 `93b076b4`）、`wireframe.rs:399`）。OCCT `ModelingData/TKBRep/BRepTools/BRepTools.cxx:185` `BndLib_Add2dCurve::Add(aC2D, aT1, aT2, 0., aBoxC);`（**精确**包围盒，B-spline 走控制多边形）；周期核实 `:210-268` 用 `aS->Value()` 精确判别；无采样、无 `1e-9`/`1e-6`。影响**是**，漏掉 pcurve UV 极值 ⇒ 窗口偏斜 ⇒ 采样点跑出 trim（board 记 `a3n00` y 溢出 +60.04）。建议：逐行移植 `BRepTools::AddUVBounds`（`BRepTools.cxx:172-330`），复用 `geom_bnd_lib_curve2d`。

**处置（⏳ 仍未修；行号已漂移）**：2026-10-06 复核，`face_uv_bounds` 现在物理行 `wireframe.rs:486`（本报告写的 `462-599` 区间已不适用），其 9 点 pcurve 采样实现仍在；忠实件 `brep_uv_bounds::uv_box_of_face`（`BRepTools::AddUVBounds`）已在仓内，但按 A23/T-59 两次尝试均回退（`step_obj_parity` 14/14→13/14，T0M bbox min[2] Δ=0.237），仍被 A13/A18/T-69 阻塞。

**处置（✅ 已修：A23，2026-10-12）**：144 行 9 点采样（含 `period_shift` 全周期回绕、`invert_uv` Newton 反演、`[0,1]²`/自然界兜底）整体删除，`wireframe::face_uv_bounds` 改为委托 `brep_tools::uv_bounds`（= `BRepTools::UVBounds(F)`，`BRepTools.cxx:64-80` → `brep_uv_bounds::add_uv_bounds_face` = `AddUVBounds`，`BRepTools.cxx:126-157`），形参 `surface` 删除、6 处调用点同步。A13 阻塞解除后 T-59 的回退**未复现**（`step_obj_parity` 14/14，T0M min[2] −425.5879 vs occ −425.5875，容差未改）。

**9｜`meshing/range_splitter/param_set.rs:86-133` 面类型由「周期标志 + 半径采样」猜｜自创**（行号为拆分前读数）
> **现址（2026-10-20）**：该判定现为 `meshing/range_splitter/param_set/surface_type.rs:33 mesh_surface_type`（T-60 已改为 `DynamicType` 精确类判定，采样臂删除）；`param_set.rs` 现为 `param_set/{mod,set,surface_type,intervals,nurbs_grid,analytical,splitter}.rs`。
`:112` `(true, false) if v_fin => SurfaceType::Sphere,`；`:132` `(r0 - r1).abs() <= 1e-7 * r0.abs().max(r1.abs()).max(1e-7)`。live **是**（`node_insertion.rs:889` —— 拆分前读数，现 `meshing/node_insertion/build.rs:109` `is_v_periodic`；`range_splitter/nodes.rs:178,203`、`model_builder/preprocessor.rs:170`、`edge_discret.rs:912` —— 现 `meshing/edge_discret/split_2d.rs:129 curve_tessellator_value_ok`）。OCCT `BRepMesh_FaceDiscret.cxx:112` `myAlgoFactory->GetAlgo(aDFace->GetSurface()->GetType(), myParameters)`；`BRepMesh_MeshAlgoFactory.cxx:64` `switch (theSurfaceType)`（11 个 case）；`GeomAdaptor_Surface.cxx:422-529` 亦为 `DynamicType()` 精确比较。影响**是（静默）**，选错 splitter 即换掉整张内部节点网格（Sphere 的 0.7 交错格 vs Cylinder 的 du 列），并决定 `factory_uses_deflection_control`；**任何 V 有限的柱/锥会被判成 Sphere**。建议：`classify_surface` 直接映射真实类型标签，删采样臂。

**处置（✅ 已修：T-60，2026-09-20）**：`classify_surface`（拆分前 `param_set.rs:93`；现 `param_set/surface_type.rs:33` `mesh_surface_type`）已改为 `GeomAdaptor_Surface::Load`（`GeomAdaptor_Surface.cxx:422-513`）的 `DynamicType` 精确类判定（RTS 递归基面 → Plane → Cylinder → Cone → Sphere → Torus → SurfaceOfRevolution → SurfaceOfLinearExtrusion → Bezier → BSpline → Offset → Other），周期标志与 `is_cylinder_like` 半径采样判别式删除；"任何 V 有限的柱/锥被判成 Sphere"的静默换网格不复存在。门禁逐项等于基线（`step_obj_parity` 14/14、`step_to_obj` 13/13、`step_obj_area` 11/11、`step_geometry_parity` 2/3、`occt-topo --lib` 1293/1）。

**10｜`brepmesh.rs:38,167-203` 旧四叉树网格器的深度上限、`/96`、`/4` 全为自造｜自创**（`brepmesh.rs` 整文件已于 `93b076b4` 删除，本篇为删除前读数）
`:38` `const MAX_FACE_DEPTH: usize = 9;` ／ `:174-175` `Some(du.max((u1 - u0) / 96.0))` ／ `:259` `(cv1 - cv0) <= (v1 - v0) / 4.0`。live **是（二级兜底）**（`brep_exchange.rs:96`、`brep_tools.rs:74`）。OCCT **未找到**：`BRepMesh_TorusRangeSplitter.cxx:34-69`、`BRepMesh_SphereRangeSplitter.cxx:25-36`、`GCPnts_TangentialDeflection::ArcAngularStep`；子分深度是 Delaunay 自适应，无 `9`、无 `/96`、无 `/4`。影响**是**。建议：标「未移植（legacy 四叉树）」并删两个 `.or_else` 兜底。

**处置（✅ 已删除：A13/A18，2026-10-12，commit `93b076b4`）**：`brepmesh.rs` 整文件移除（`MAX_FACE_DEPTH = 9`、`/96`、`/4`、`depth < MAX_FACE_DEPTH` 随之消失），`brep_tools` 的三级回退链收成单一 `incremental_mesh_to_shape_mesh`。2026-10-06 的复核读数（`brepmesh.rs:38` 等）为删除前记录。

**处置（✅ 已删除：A18/A19，2026-10-12）**：`crates/occt-topo/src/brepmesh.rs` **整文件删除**（−602 行），`pub mod brepmesh` 摘除；两个 `.or_else` 兜底同步移除——`brep_tools.rs:74` 的三级链改为单一 `incremental_mesh_to_shape_mesh`（失败即空三角化），`brep_exchange.rs:96` 的两级回退早先已随 A17/T-53 删除。两个测试调用点（`step_obj_gates::cylinder_step_mesh_covers_full_u_period`、`boolean_mesh_exchange_gates::real_brepmesh_and_iges`）改用 `shape_mesh::mesh_shape`（忠实 `BRepMesh` 管线）。`wireframe.rs` 的平面机器（`orient3`/`is_convex`/`point_in_triangle_2d`/`ear_clip`/`bridge_holes`/`planar_polygon_triangulate`，发现 4）随之一并删除；`brep_surface::surface_closest_params` 由此失去最后一个调用方（已就地标注 `allow(dead_code)` + 待接线说明）。

**11｜`step/read_geometry.rs:348-370` `ProjectAct` 缺 Ellipse/Parabola/Hyperbola 精确臂｜未登记**（行号为拆分前读数）
> **现址（2026-10-20）**：`ProjectAct` = `step/read_geometry/shape_analysis.rs:52 shape_analysis_project_act`；三个精确臂已按 T-56 补齐（`:111` hyperbola / `:113` parabola / `:117` ellipse）。
`:349-366` `if curve.is_line() { ... } else if let Some(c) = curve.gp_circ() { ... } else { project_on_segments(..., 25, ...) }`。live **是**。OCCT `ShapeAnalysis_Curve.cxx:382` `case GeomAbs_Parabola:` / `:383` `theProjParam = ElCLib::Parameter(theCurve.Parabola(), thePoint);` / `:394` `case GeomAbs_Ellipse:`。影响**是**。建议：补 `ElCLib` 精确臂（`ShapeAnalysis_Curve.cxx:376-400`）。

**处置（✅ 已修：随 T-56，见发现 6 的处置）**：`ProjectAct` 现按 `ShapeAnalysis_Curve.cxx:355-477` 的 switch 分派 Circle/Hyperbola/Parabola/Line/Ellipse 到精确 `ElCLib::Parameter`，`default:` 才走分段搜索；新增 3D `clib::{ellipse,hyperbola,parabola}_parameter` 与 `parameter_{elips,hypr,parab}`。

**12｜`brep_exchange.rs:118,125` + `occt-core/src/io/ply.rs:95-102` PLY 焊接 + 头/属性类型偏离 RWPly｜自创/未登记**
`brep_exchange.rs:118` `weld_vertices(&mut mesh, 1e-9);`；`ply.rs:99` `"property list uchar int vertex_indices\nend_header\n"`。live **是**。OCCT `RWPly_PlyWriterContext.cxx:276` `NCollection_Vec3<int>(myVertOffset) + theTri`（**每面重复自身 node+偏移，从不合并**）；`:214` `"property list uchar uint vertex_indices\n"`；`:156` comment 行。影响**是**，PLY 顶点数（盒体 24→8）与面索引全不同。建议：删 `weld_vertices`，改 per-face 顶点池。

**处置（✅ 已修：T-62，2026-09-20）**：① `brep_to_ply`（`brep_exchange.rs:142`）已删除 `weld_vertices(1e-9)`（`:137-141` 注释写明 OCCT `RWPly_PlyWriterContext.cxx:276,300` 按面各自 node 块 + `myVertOffset`、从不跨面合并 ⇒ 盒体 24 条 vertex 记录）；② `ply.rs:99-100` 已写 `property list uchar uint vertex_indices`（`RWPly_PlyWriterContext.cxx:214`，原为 `int`）。**注意**：`brep_to_stl_binary`（`brep_exchange.rs:130`）仍保留焊接——OCCT STL 写出同样按面、焊接不影响输出字节（A26 已备案）。

**13｜`occt-core/src/io/stl.rs:92,112,214` STL 退化法向阈值 / 头 / 格式嗅探自创｜自创**
`:214` `if len < 1e-12 { [0.0, 0.0, 0.0] }`；另 `:112` `let name = b"solid generated by occt-core";`、`:92` `starts_with("solid") && contains("facet")`。live **是**。OCCT `RWStl.cxx:325` `if (aVNorm.SquareMagnitude() > gp::Resolution())`，`gp.hxx:60` `Resolution() { return RealSmall(); }` = `DBL_MIN`；`:374` 的 80 字节头；`RWStl_Reader.cxx:218` 按前 134 字节非 ASCII 字节嗅探。影响**是**，退化三角形法向被清零（<1e-12 vs OCCT 1e-308 量级）；二进制头字节必然不同。建议：用 `RealSmall()` 等价常量，移植 `RWStl.cxx:374` 头与 `RWStl_Reader.cxx:218` 嗅探。

**处置（✅ 已修：T-62，2026-09-20）**：退化法向判据改为**平方量**与 `gp::Resolution()`（= `RealSmall()` = `DBL_MIN`）比较（`stl.rs:225-226` 注释记录原为自创 `|cross| < 1e-12`）；二进制 80 字节头改为 OCCT 字面量（`RWStl.cxx:374-375`）、ASCII 头改 `"solid \n"`（`cxx:304-305`）、格式嗅探只看前 5 字节 `solid`（`cxx:523-531`，删 `contains("facet")`）。

**14｜`iges/curve_kind.rs:36` IGES 曲线族分派（原采样阈值）｜已修（见下）**
`:168` `if c.is_periodic() || (max_d2 - min_d2) / max_d2 < 0.02 { CurveKind::Circle }`。live **否**（无门禁引用 `write_iges`）。OCCT `GeomToIGES_GeomCurve.cxx:504` `if (start->IsKind(STANDARD_TYPE(Geom_Circle)))`；完整球走 `GeomToIGES_GeomSurface.cxx:576-585` → `:1381` `IGESSolid_SphericalSurface`，Faces 模式（`write.iges.brep.mode = 0`，`IGESData.cxx:90-94`）下则走通用 `TransferSurface` 的 120 回转面 + 两条经线弧。影响：否（门禁外）。

**处置（✅ 已修：T-78 / A26，2026-09-20 → 2026-10-13）**：① 曲线族改为**精确类型分派** `iges_curve_kind`（`iges/curve_kind.rs:36`，= `GeomToIGES_GeomCurve::TransferCurve` 的 `IsKind` 链 `cxx:75-116`），上面那条 6 点采样 + `<2%` 阈值与 `:390` 降弦线整体删除；② 球/柱/锥/环在 Faces 模式下忠实走通用 120（`iges/emit_surface.rs:532 emit_local_revolution_surface`，`cxx:696-993`），BRep 模式专有的 192/194/196/198 已就位但按 OCCT 默认配置标 **Not wired**（`cxx:555-598`）；③ 平面走实体 108（`iges/emit_curve.rs:33-66`），`:435-438` 的降 108 分支随 `iges/wire_helpers.rs:113 face_uv_bounds_finite` 归一。对拍：`iges_check` 14/14 `ok`；参数段记录多重集 vs `_igesdump/oracle/*.iges` 10/14 逐字节一致（`iges/emit_surface.rs` 的 `u_reorigin`/`v_reorigin` 反周期化、`iges/emit_conic.rs:17 emit_whole_period_ellipse` 全周椭圆支为其条件），`OffsetPlaneHoleEdge` 仅缺 314/406（颜色/名字）。

**15｜`step/write_context.rs:16-17,43` + `mesh_to_brep.rs:102,109,184` 写侧/网格回灌的自创规则｜自创**（均非门禁路径）
`step/write_context.rs:43` `let n = 8;`、`:16-17` 曲面 6×6 采样重拟 vs OCCT `GeomToStep_MakeCurve.cxx:94-99` → `MakeBoundedCurve` 写**真实极点**（门禁不走写侧）。`mesh_to_brep.rs:102` `make_wire(&[e_ab, e_bc, e_ca])`；顶点按 1e-9 归并、Vertex 容差 0.0；`edge_use==2` → `Solid`；OCCT `BRepBuilderAPI_MakeShapeOnMesh`：`:109` node 1:1 + 容差 `BRepLib::Precision()`=1e-7、`:127/:138` 跳过退化三角形、`:184` 只返回 `Compound`。`mesh_to_brep` 影响**是（BOP 侧）**（历史板 `_board.md` T-01 已定位到此；该板已删 `35d16da9`）；建议按 `MakeShapeOnMesh` 移植并成套移 `MakeWire::Add` + `MakeFace` 朝向规则。

**处置（STEP 写侧 ✅ 已修，2026-10-07 三轮）**：`step/write_context.rs:16-17` 的曲面 6×6 采样重拟（`fit_bspline_surface` + `fit_surface_grid`）**整体删除**，`emit_surface` 的非解析面分支也不再拟合。现按 `GeomToStep_MakeBoundedSurface.cxx:41-88` 直接用面自身的 `osculating_bspline`（Bezier 经 `GeomConvert::SurfaceToBSplineSurface`、`Geom_RectangularTrimmedSurface` 剥离基面），周期面按 `cxx:46-52` 逐向 `SetU/VNotPeriodic`（`bspl::unperiodize_direction`，与 IGES 实体 128 同一调用）；`format.rs::write_bspline_surface` 改为 `GeomToStep_MakeBSplineSurfaceWithKnots.cxx:150-163` 的属性顺序——多项式写简单实例（布局 = OCCT 自身输出 `data/occ/T0M.stp:901`）、有理写复实体（= `data/occ/ATU01038.step:31351-31372`）。**行号订正**：本报告写的 `:16-17`/`:43` 已不适用，现为 `write_context.rs:19 exact_bspline_of`、`:55 bounded_bspline_surface`、`:412 emit_surface` 的 splines 臂；`fit_bspline_curve`/`fit_surface_grid` 在 `step/` 内已无符号（仅 `tests.rs:302` 夹具仍用 `fit_surface_grid`）。余项已就地 UNPORTED：`RECTANGULAR_TRIMMED_SURFACE` 包装（`cxx:82-88`）；曲线侧 `GeomToStep_MakeBoundedCurve.cxx:46-51` 的 `SetNotPeriodic` **已收口（2026-10-15，T-140 / 包 P010）**：`write_context.rs::bounded_bspline_of_curve`（`cxx:42-62` 整臂）+ `open_periodic_bspline`（`BS = B->Copy(); BS->SetNotPeriodic()`），裁剪 B-spline 臂也在 `Segment` 前恢复 `B->IsPeriodic()`（`MakeCurve.cxx:73`），该 UNPORTED 注释已删除；**曲线/曲面的 `KnotSpec` 与曲线 `closed` 标志亦已收口（2026-10-15，T-141 / 包 P011）**：新增 `occt-core/src/bspl/knot_analysis.rs`（`BSplCLib::KnotForm`/`MultForm`/`KnotAnalysis`，`BSplCLib.cxx:602-753`）与 `GeomBSplineCurve::{is_closed,knot_distribution}`、`GeomBSplineSurface::{u,v}_knot_distribution`，`step/format.rs` 两写器改由几何推导（对照 OCCT 自身输出：`data/occ/ATU01038.step` 245 `PIECEWISE_BEZIER_KNOTS` + 106 `QUASI_UNIFORM_KNOTS`，`bottom.step` 934）。`mesh_to_brep.rs` 的部分**已收口（2026-10-16，包 P025 / T-155，commit `8d77b13a`）**：`crates/occt-topo/src/mesh_to_brep.rs` 现为 `BRepBuilderAPI_MakeShapeOnMesh`（`cxx:74-263`）忠实件 `MakeShapeOnMesh` —— 节点 1:1 建点于 `BRepLib::Precision()`（1e-7）、共享边按规范节点下标对登记（`NCollection_IndexedDataMap::Add` 的首次值语义）、下标退化与 `gp::Resolution()` 退化三角形跳过、每三角形平面面按 `cxx:213-228` 逐边定向且法向为 `BRepAdaptor_Curve::Line()` 的 `d1 x d2`（`Precision::SquareConfusion()`）、收尾只返回 `TopoDS_Compound`；`Vertex` 容差 `0.0` 与自创三角形法向已不存在。剩余的位置焊接（`weld_nodes`，本仓自带的 `1e-9` 网格，OCCT 无此步）、闭合 2-manifold 判据与 `OrientClosedSolid`/散度定理绕向均逐处标 `LOCAL:` 并在注释里写明非 OCCT 步骤。证据：`cargo test --lib` **1251/0**；P010/P011 重跑 `occt-topo --lib` 1251/0、`modeling_exchange_gates` 9/9、`step_obj_gates` 4/4、`export_data_obj` 15/15（v/f+bbox 与 T002 冻结表逐位一致）；P025 重跑 `cargo check --manifest-path crates/occt-topo/Cargo.toml --offline` 0 error、`occt-topo --lib` 1251/0、`step_obj_gates` 4/4（115.7s）、`export_data_obj` 15/15 逐位一致。

**16｜`vrml.rs:92` + `gltf.rs:1-13,56` + `mesh.rs:50-107` 展示类导出（已登记）｜已登记**
`vrml.rs:92`（`solid TRUE`）；`gltf.rs:56` `let mesh = crate::shape_mesh::mesh_shape(shape, deflection);`。live **否**。OCCT `VrmlData_IndexedFaceSet.cxx:493`（`IsSolid=false`，见 `VrmlData_ShapeConvert.cxx:360`）；`RWGltf_CafWriter.cxx:258,356`（Y-up/单位）、`:378`（无 NORMAL 不写）、`:426`（TEXCOORD_0）；`mesh_sphere`/`mesh_cylinder` 连 deflection 参数都没有（OCCT `BRepMesh_IncrementalMesh.cxx:50`）；`compute_vertex_normals` 退化回零矢量 vs `Poly_Triangulation.cxx:468` 的 (0,0,1)。影响：否。建议 `vrml.rs:92` 改 `solid FALSE`。

**处置（✅ 部分已修：T-62，2026-09-20）**：`vrml.rs:95` 已改 `solid FALSE`（`VrmlData_ShapeConvert.cxx:356-361` 的 `IsSolid=false`，原写 `TRUE`）；`gltf.rs`/`mesh_sphere`/`mesh_cylinder`/`compute_vertex_normals` 的偏离仍为已登记项。

**17｜已登记的 UNPORTED / PARK 清单（无需动作）｜已登记**
`brep_bnd_lib.rs:13-24`（三角化臂 PARK）、`:58`（pcurve-only 边 PARK）；`model_healer.rs:40-53`（`DEGENERATE_AREA_EPS` 自承非 OCCT 派生）；`delaun_index.rs:612-616`（DUPLICATE PORT 非 live）+`:627-631`（`UNPORTED_DETERMINANT_GUARD`）；`face_discret.rs:471-497` `is_degenerate`（非 live 分支）；`step/read_topology/step_to_geom_bspline.rs:94`、`step/read_topology/translate_face.rs:266`、`step/read_topology/geometric_tool.rs:141`（原写 `step/read_topology.rs:207,1028,1197`；2026-10-14 复核：`TranslateEdgeLoop` 与 `MakeTrimmedCurve(2d)` 均已移植，余项 `Geom2dConvert::CurveToBSplineCurve(theTrimmed)` 在 `step/read_topology/step_to_geom_curve2d.rs:211`）、`step/read_topology/step_to_geom_bspline.rs:137-141`（原写 `:250-254`，ADVANCED_FACE 参数顺序自适应）；`step/read_geometry/mod.rs:189`（`resolve_surface` 的 `OFFSET_SURFACE` 臂）、`step/read_topology/translate_mapped_item.rs:129`（`compute_axis_transform`，拆分前 `read_geometry.rs:856`）。影响：`p04/p05` 未移植项是 `Shape`/`Shape-2` 残差（`step_obj_parity` 容差 0.1/0.05）的根因，与 `brep_exchange.rs:50-52` 自承的「SURFACE_CURVE pcurve 被丢」同源。建议：补 `StepToGeom::MakeTrimmedCurve`（`StepToGeom.cxx:2376-2394`）/`MakeTrimmedCurve2d`（`:2517-2561`）。

**18｜低危：参数/常量级偏离（详见文末「低危偏离」节）｜自创为主**
`param_resolution` 的 `h=1e-4` 差分（锥面静默错臂）、`angle_interior` 回退、`shape_size` 下限、Parabola/Hyperbola min-points、Bezier `AdjustRange` 永不触发、`impl DeflectionMesh for Delaun` 未 `Scale`、`deflection.rs` 采样偏转、`ply.rs` 读侧。门禁层面均未报。

**19｜`brep_exchange.rs:12-21,26-47` OBJ/STL/PLY 写出漏掉 `RWMesh_FaceIterator::TriangleOriented` 的 REVERSED 面翻转｜自创（漏移植）**
`shape_mesh_to_obj`（`brep_exchange.rs:12`）直接按 `mesh.triangles` 写 `f n0 n1 n2`，`shape_mesh_to_stl`/`shape_mesh_to_ply` 同。OCCT 写侧的取向规则在 `RWMesh_FaceIterator.hxx`：

```cpp
Poly_Triangle TriangleOriented(int theElemIndex) const
{
  Poly_Triangle aTri = triangle(theElemIndex);
  if ((myFace.Orientation() == TopAbs_REVERSED) ^ myIsMirrored)
  {
    return Poly_Triangle(aTri.Value(1), aTri.Value(3), aTri.Value(2));
  }
  return aTri;
}
```

`Poly_Triangulation` 存的是 UV-Delaunay 绕向（= **曲面**法向），不含面出现朝向；`RWMesh_ShapeIterator` 走原始 `TopoDS` 取 `myFace.Orientation()`，写侧据此交换后两个节点。本端口把面统一存 `Oriented(FORWARD)`（`wire_builder.rs:587` = `IMeshTools_ShapeExplorer.cxx:101`）后直接写三角形，翻转整段缺失。live **是**（四道门禁出口）。

实测（`data/occ/T0M.stp`，1778 面，其中 REVERSED 616 面，`model_probe --faccori` 与 `occt_probe` 的 `RAW ptr=... orient=` 逐面一致）：修前 `data/output/T0M.obj` 同向内部边 **9376** 条（`data/occ/occ-T0M.obj` 基线 0）、与基线绕向相反的配对三角形 165/820、散度定理签名体积 **1,488,086.7**（基线 mesh 2,025,450.9；OCCT 解析 `BRepGProp` 2,028,889.2）低 **26.6%** ⇒ 616 个 REVERSED 面**全部**反绕，背面剔除/单面光照下即呈现为「网格缺面」。

**处置（✅ 已修：2026-10-07）**：`incremental_mesh/discret_root.rs` 新增 `face_occurrence_reversed`（从 `model.shape()` 按 `faces_of` 顺序读出现朝向，索引与 `wire_builder.rs:586` 的 `model.add_face` 同序）与 `oriented_triangle`（= `TriangleOriented`），`build_shape_mesh`（`:245`）与 `build_shape_mesh_wireframe`（`:301`）拼三角形时逐面应用。`myIsMirrored`（含负行列式的出现位置）**无对应物**——端口形状尚无 location，已就地注释标明。实测：同向内部边 9376→**0**、签名体积 1,488,086.7→**2,026,289.5**（对基线 mesh 差 0.04%、对解析差 0.13%），表面积不变（192654.6）。门禁：`step_obj_parity` 1 passed、`fuse_box_cylinder_is_closed_solid` 1 passed、`occt-topo --lib` 1255 passed / 26 failed（该 26 项与 `tmp_test*.txt` 中的既有清单逐名相同，全为写临时文件 `os error 5` 的环境失败，与本次改动无关）。

**渲染级交叉验证（2026-10-07）**：以面出现朝向做背面剔除的光栅化对拍（`T0M.obj` vs `occ-T0M.obj`，同一相机，900x700）——端口覆盖 **75946** px、参考 **75948** px、深度差 **0** px，仅 2 个孤立单像素（三角形边界光栅化并列）；作为敏感性对照，把同一 OBJ 全幅翻转绕向后深度差跳到 **72284** px（95% 覆盖像素），证明该探针确能捕捉绕向缺陷。即「缺面」在渲染层已消失，与发现 19 的向量级指标（同向内部边 0、签名体积差 0.04%）互相印证。

**19b｜✅ 已修（2026-10-07）：相邻面共享边 T 型接点，3643 → 250 条开放边（基线 4）**

同一 `data/output/T0M.obj` 修前有 **3643** 条只被一个三角形使用的开放边（基线 `data/occ/occ-T0M.obj` 4 条），按顶点连通聚成 71 个缝、每缝约 73 条边；缝的顶点数恰为相邻两面各自离散点数之和（如 37+36=73），即两面在同一几何边上取了不同的点集 ⇒ T 型接点。两支 mesh 表面积 192654.65/192658.64（相对 2e-5）⇒ 覆盖面相同，缝不形成可见缺口。

**根因不在网格侧，在 STEP 读入侧的 `ShapeFix_Shape` 共享 `ShapeBuild_ReShape`**：`FromSTEP.exec.op` = `FixShape`（`STEPControl_Controller.cxx:201`）给一次 transferred root 的**所有面**传同一个 `ShapeBuild_ReShape`（`ShapeFix_Shape.cxx:75`、`ShapeFix_Shell.cxx:108`、`ShapeFix_Face.cxx:379`），并以 `myResult = Context()->Apply(S)`（`cxx:257`）收口。于是某一面的 `ShapeFix_Face::FixMissingSeam`（`ShapeFix_Face.cxx:492-498`）切/重建一条边时，替换会经 `Apply` 落到**邻面**上，几何边两侧共用同一个 `TopoDS_Edge` TShape。端口这段曾被移植成显式开关 `OCCT_SHARED_HEAL`（`step/read_topology/resolver_context.rs::current_heal_context`/`open_heal_context`），默认关闭 ⇒ 只有一侧被重建，另一侧留着几何重合的**另一条** `TopoDS_Edge`；BRepMesh 的 `IMeshData_Edge` 按 TShape 建（`BRepMesh_ShapeVisitor`），两条边各自 `BRepMesh_EdgeDiscret::Tessellate3d`，采样点沿曲线错开约 0.1 个弦长 ⇒ 邻面边界折线不重合 = T 型接点。OCCT 侧无此开关。

**处置**：删掉该开关，`cxx:75/257` 的共享 `ReShape` 成为唯一路径（端口形状尚无 `ShapeFix_Shape` 失败重试的其它分支）。

实测（`data/occ/T0M.stp`，`model_probe --eshare` 数模型边/pcurve，`.target-gate` 的 OBJ 顶点 1e-6 焊接开放边普查）：

| 指标 | 修前（开关关） | 修后 | OCCT 基线 |
|---|---|---|---|
| 模型边 / 单 pcurve 边 | 5005 / 1298 | **4437 / 78** | — |
| 开放边 | 3643 | **250** | 4 |
| 开放缝 | 71 | **7** | 1 |
| 网格顶点 / 三角 | 60448 / 67213 | **60644 / 67532** | 60548 / 67366 |
| 表面积 | 192654.648 | 192654.622 | 192658.641 |

同轮横向验证（同一普查口径，`data/occ` 八模型）：`a3n00` 开放边 **571 → 0**（基线 0）、`acs10` **646 → 4**（基线 0）、`TDB`/`top`/`bottom`/`motoc`/`ATU01038` 不变；`data/` 15 个 `*.step` 的导出 OBJ 与修前**逐字节相同**（含 `Cube 24/12`、`Cone 195/301`、`Sphere 642/1244`、`Torus 1369/2592`、`Shape-1 3343/4336` 等既有基线数）。门禁：`step_obj_gates` **4 passed**、`fuse_box_cylinder_is_closed_solid` **1 passed**、`occt-topo --lib` **1255 passed / 26 failed**（26 项与既有清单逐名相同，全为写 `%TEMP%` 的 `os error 5` 环境失败）。

**余项（未修，另因）**：T0M 剩 250 条开放边，聚成 7 缝 —— 4 条在 `x=11.010` 平面上的圆环（`bbox=[11.010,-203.853,41.720]-[11.010,-198.433,46.992]` 等）与端口自身重建有关；另 1 条 `bbox=[15.000,-198.365,-111.074]-[35.000,-170.640,-100.983]` 与基线那唯一 4 边缝重叠区相同，是两侧**共有的**真缺口。`TDB` 1173（基线 930）、`top` 500（基线 0）、`bottom` 320（基线 0）不随该 pass 变化，且 `TDB` 的 `--eshare` 单 pcurve 边只有 37 条 ⇒ 与共享边（19b）**无关**，属另一起因（`data/occ/TDB.stp` 基线自身也有 930 条，该模型两侧都是「漏」的），未在本轮处理。

## 附：抽样逐行核对确认忠实、不要动的部分

- `range_splitter/splitter.rs:534-627` Torus ↔ `BRepMesh_TorusRangeSplitter.cxx:21-116`（`oldDv`、`Du *= min(oldDv,Du)/aa`、`ru > 1e-16`、`aa < gp::Resolution()`、`nbU = max(nbU, nbV*diffU*R/(diffV*r)/5.)`、`fillParams` 的 `theScale` 0.5/2/3）；`:386-419` Sphere ↔ `BRepMesh_SphereRangeSplitter.cxx:21-56`（`0.7*`、`PCONFUSION` 上界、交错 `aHalfDu`、`computeStep`）；Cylinder 的 `nbV=0`（OCCT 注释块）、Cone、UVParam 亦对齐
- `range_splitter/param_set/{intervals,nurbs_grid,splitter}.rs`（拆分前 `range_splitter/param_set.rs`）的 `update_range`/`computeLengthU,V`/`computeTolerance`/`computeDelta`/`filterParameters` 忠实；`node_insertion/mesh_finish.rs:199` `cells_count`（拆分前 `node_insertion.rs:881-945`）↔ `BRepMesh_GeomTool.cxx:465-512` + `ComputeErrFactors:32-84` + `AdjustCellsCounts:86-144`
- `delaun/constants.rs:150-183` `MakeCircle` ↔ `BRepMesh_CircleTool`；`delaun/{constants,triangulation,frontier}` 的 `createTriangles`/`createTrianglesOnNewVertices`（含 `cxx:703` 无条件 `ProcessConstraints`）/`isBoundToFrontier`/`cleanupMesh`/`frontierAdjust`/`meshLeftPolygonOf`/`findNextPolygonLink`/`checkIntersection`/`cleanupPolygon` 逐行对上
- `face_discret.rs:370-439` FaceChecker ↔ `BRepMesh_FaceChecker.cxx:150-186` + `Accept`（5° 切向阈值、`pi*(2*defl)^2` 小环判据）；`Classifier::RegisterWire/Perform` 忠实
- `edge_discret/{split_2d,curve_tessellator}.rs`（拆分前 `edge_discret.rs`）的 `splitSegment`/`splitByDeflection2d`/`AddPoint`/`PerformCircular`（`min(ceil(diff/Du),1e6)`）/`ArcAngularStep`/`PConfusion()/10` 均对齐；`incremental_mesh/discret_root/self_intersect.rs:21` `AMP_ITERS = 5`（拆分前 `discret_root.rs:570`）↔ `BRepMesh_ModelHealer.cxx:179` `aIterNb = 5`；`deflection_control/debug_flags.rs:203` `MAX_PASSES = 11` ↔ OCCT `aIterationsNb`
- `step/read_geometry/curves.rs:26` `shift_displaced_line`（拆分前 `read_geometry.rs:476-504`）↔ `TranslateEdge.cxx:461-469`；`curves.rs:72` `update_param3d`（拆分前 `:605-700`）↔ `StepToTopoDS_GeometricTool.cxx:238-406`；`shape_analysis.rs:188` `shape_analysis_project` ↔ `ShapeAnalysis_Curve.cxx:147-201`（含 `:194` `delta = min(GAC.Resolution(preci), (uMax-uMin)*0.1)`）；`ProjectAct` closed/old-solution ↔ `:480-495`；`[40,20,25,40]` ↔ `:449`；`(w1, w1+2π)` ↔ `ElCLib.cxx:139-148`（可疑但仅 `p1≈p2` 全周期椭圆可达：`curves.rs` 的椭圆臂 `atan2(-v·ydir/b, v·xdir/a)`（拆分前 `read_geometry.rs:584-607`）与 `ElCLib.cxx:1234-1248` 符号相反）
- `brep_bnd_lib.rs:56-141` ↔ `BRepBndLib.cxx:81-215`（`useTriangulation=false`）；`prs3d_get_deflection`（`brep_exchange.rs:56-77`）与 `Prs3d.hxx:83-105` 逐行等同
- `occt-core/src/io/obj.rs:1-9` 已声明「不是 `RWObj_CafWriter` 的移植」：**读侧**可用；**写侧**缺 `vn`（`RWObj_CafWriter.cxx:317` `if (theWriter.HasNormals() && !writeNormals(...))`、`RWObj_ObjWriterContext.cxx:281`），`brep_exchange.rs:15,18` 恒写空 normals，`data/occ-cube.obj` 含 `vn`。消费者只读 `v `/`f `，现有断言不失败 —— 备案。

## 附：低危偏离（行号已核）

**2026-12-05 新增（`ParametricDelaun::to_face` 早退已删除）**：`node_insertion/parametric.rs:35` 原有 `if delta.0.abs() <= 1e-16 || delta.1.abs() <= 1e-16 { return p; }` 的早退，OCCT 无此分支 —— `BRepMesh_DefaultRangeSplitter.cxx:92-98` 的 `Scale` 只有单一路径（to-face 为 `(p - range.first) / delta`，反向为 `p * delta + range.first`）。`myDelta` 仅在离散 range 塌缩（`computeDelta` 以 range 长度作除数）时为 0，OCCT 直接承载由此得到的 infinity 而不分支。已删除该早退，`to_param`/`to_face` 各补 `Scale` 出处注释。A/B 实证（`export_data_obj -- data/occ` 八模型，带早退 vs 删早退，同一二进制逐位对比）：`ATU01038=22558`、`T0M=67376`、`TDB=80140`、`a3n00=12472`、`acs10=46562`、`bottom=23557`、`motoc=13944`、`top=22800`，**两轮完全相同**；`data/` 15 模型 v/f 仍逐一等于 `data/occ-*.obj`（`linkrods` 3494/5078），`step_obj_gates` 4 passed。故该早退在当前模型集上不可达，删除为对齐而非行为修正。

**2026-12-05 新增（`Contains` 数值健壮化，不涉及控制流）**：`delaun/triangulation.rs:214` `contains` 在 `BRepMesh_Delaun.cxx:2627-2631` 的 `else` 分支（`aSqMinDist <= theSqTolerance` 且最近边 `Movability() == BRepMesh_Free`，OCCT 自己用它表示「点落在这条自由边上」，并置 `theEdgeOn = e[aEdgeOnId]`）之后，把该边的 `theDistance` 置 0 再参与 `cxx:2637` 的 `theDistance[0..2] >= 0` 合取。OCCT 原文只读符号：`theDistance` 在此处是两个近共线向量的叉积，末位是相消噪声而非侧别。实证：`data/linkrods.step` 离散面 35（= OCCT model face 16，BSpline）第 1 遍偏转控制的第 28 个控制点（结构 node 91 = 三角形 (49,18,37) 的**重心**）恰好落在 node 90（线段 (37,49) 的**中点**）与 node 18 的中线上，属 on-edge 插入；同一 `calculateDist` 下 OCCT 叉积 `+4.34e-17`、port `-1.74e-18`（坐标差 1~2 ulp，来自 `scale()` 的 face-basis 往返），仅符号相反。修前该点被 `Contains` 判外、`createTrianglesOnNewVertices` 落空（`POSTDUMP MISS v=91`），面收在 114v/186f，OBJ `3493/5076`；修后 `115v/188f`，OBJ `3494/5078`，与 `data/occ-linkrods.obj` 一致。`export_data_obj` 15/15 个模型 v/f 逐一对上 `data/occ-*.obj`，`step_obj_gates` 4 passed。

`range_splitter/param_set/surface_type.rs:134` `param_resolution`（拆分前 `param_set.rs:205-215`）的 `let h = 1e-4;` 差分分支 vs `GeomAdaptor_Surface.cxx:1828-1888` 解析分支（Plane `R3d`、Cylinder `R3d/(2R)`→`2*asin`、Cone `R3d/R`、Sphere、Torus、Bezier/BSpline）——差分在柱/球/环 ≈`tol/R`，**但锥用 V 中值半径，OCCT 用 V 两端最大半径** ⇒ 静默错臂。`deflection_control/debug_flags.rs:595-600` `angle_interior` 回退成 `angle`，OCCT `BRepMesh_IncrementalMesh.hxx:104-107` 是 `2.0 * Angle`（live 经 `incremental_mesh/discret_root/mod.rs:25-26` 的 `init_parameters` 已归一化）。`deflection.rs:69` + `edge_discret/edge_deflection.rs:23` `let shape_size = max_shape_size.max(relative);`（拆分前 `edge_discret.rs:616` 的 `box_max_dimension.max(relative_deflection)`） vs `BRepMesh_Deflection.cxx:42-43` + `BRepMesh_ShapeTool.cxx:93`（`BoxMaxDimension` **覆盖**初值；live 版本 `model_builder/preprocessor.rs:22` 写法正确）。`meshing/edge_discret/split_2d.rs:173` `tessellator_min_points`（拆分前 `edge_discret.rs:949-957`）Parabola/Hyperbola min-points 门槛退到 2，OCCT `BRepMesh_CurveTessellator.cxx:100-112` 对 Circle/Ellipse/Parabola/Hyperbola 都是 4（已登记）。`range_splitter/splitter.rs:656-665` OCCT 的 Bezier `AdjustRange` 有效性检查（`myIsValid=false`，`BRepMesh_NURBSRangeSplitter.cxx:298-311`）**永不触发**，因 `classify_surface`（现 `range_splitter/param_set/surface_type.rs:33` `mesh_surface_type`；拆分前 `param_set.rs:86-124`）从不返回 `BezierSurface`。`deflection_control/debug_flags.rs:43-62,466-468` `impl DeflectionMesh for Delaun` 不做 `getRangeSplitter().Scale(...)`，把 face-basis 坐标当 UV 求值（OCCT `BRepMesh_DelaunayDeflectionControlMeshAlgo.hxx:197,375,427`；live 走正确的 `node_insertion/parametric.rs:33` `ParametricDelaun`（拆分前 `node_insertion.rs:838-861`）⇒ 仅测试受影响）。`deflection.rs:102-190` `curve_deflection`/`surface_deflection`（按 `samples` 采样 + 重心网格）：OCCT 无对应函数，文件头**未登记**这两支。`occt-core/src/io/ply.rs` **读侧** `parse_ply`/`to_triangulation`：OCCT 8.0.0 中**无对应物（TKDEPLY 只有写出类）**——纯自创但不进门禁。
