# OCCT Rust 移植代码层审查（2026-11-28）

本清单按当前 Rust 源码审查，不把历史 goal/state、README 叙述或 `UNPORTED` 总数当作结论。检查了 crates 下 Rust 文件中的 `UNPORTED`、`todo!`、`unimplemented!`、显式 fallback、unsupported entity 分支，以及模块文档声明的未实现行为。下列是可直接从当前代码确认、影响面较大的缺口；不是对 OCCT 全部约 200 万行逐成员完整核对。

## 当前代码直接暴露的缺口

| 领域 | 代码证据 | 当前影响 |
|---|---|---|
| STEP 文本编码 | `crates/occt-exchange/src/step/clean_text.rs` 明确未实现 `\P{N}\` 与 `\S\` 字符表 | 遇到这些 STEP 字符编码时，文本还原无法保证与 OCCT 一致。 |
| STEP 样式与属性 | `step/read_colors.rs` 已实现 representation root/leaf 的颜色与可见性应用；CAF layer/color 根级读写已接入。剩余差异集中在 visual material 纹理/alpha mode 等 STEP 不易表达的属性。 | 普通表示根、SHUO occurrence 与 Face/Edge/Vertex/Shell/Wire/Solid 子形状的颜色写出、SHUO 和子形状可见性写出已接入；visual material texture/alpha mode 尚未映射。 |
| STEP CAF 元数据端到端传递 | `caf_attr_scan.rs` 扫描 layer/material/SHUO；Reader 消费 layer `AssignedItems`、建立 NAUO/XCAF component tree、关联 material property chain、读取 density measure，并识别 complex SHUO。Reader 先构建 SHUO 链再应用 model style，命中组件引用时将曲面/曲线颜色和可见性写到 SHUO 节点。Writer 由 `StepAssembly` 输出 assembly/NAUO、映射 XCAF component label 写出 SHUO complex entity，输出产品级曲面/曲线颜色及图层 assignment，并将经典材料名称/说明/密度附到对应产品定义。装配 occurrence 的 SHUO 曲面/曲线颜色与可见性现已写为 context-dependent override，并按 NAUO 的 PDS 精确关联 SRRWT；普通 BRep 文档的 Face/Edge/Vertex/Shell/Wire/Solid 子形状颜色及可见性现通过拓扑项映射写出；装配产品子形状颜色及可见性已通过产品几何项映射写出；writer 启用 vis material mode 时，XCAF visual material 的 diffuse、透明度与 specular 会写为 STEP surface rendering properties，PBR 转 common 后输出，纹理与 alpha mode 未映射。 | 纳入范围：字符页表、layer 赋值/写出、SHUO 的 NAUO 路径绑定、经典 material 与 visual material 属性链、根及子形状样式读写；AP242 GDT、ProductMetadata、View、External References 不顺带纳入。 |
| STEP 实体转换 | FacetedContext→`POLY_LOOP` 写出已补齐于 `step/topo_to_step/make_step_wire.rs`；非周期闭合基线 degenerate `TRIMMED_CURVE` 已补齐于 `step/read_topology/step_to_geom_curve.rs`。`SRRReversed` 已在 `step/read_assembly.rs::nauo_target` 应用，不是缺口。 | 本轮列出的窄实体转换项已完成；`translate_tessellated.rs` 已处理 tessellated solid/shell/surface-set/face 四类。文本编码和样式元数据仍单独跟踪；unknown-type 错误返回不单独计缺口。 |
| IGES 实体覆盖 | 对照 `occt-exchange/src/iges_read/iges_to_brep_curve_and_surface.rs`、`iges_to_brep_topo_curve/mod.rs`、`iges_to_brep_topo_surface/transfer.rs`、`igessolid.rs` 的分派，与 OCCT `IGESToBRep.cxx:128-350`、`TransferBasicCurve.cxx:164-233`、`TransferBasicSurface.cxx:180-256` | 已对照的 basic/topo curve、basic/topo surface、BRep 实体 type 分派与 OCCT 相同。Rust 默认类型错误对应 OCCT null shape/unsupported entity 路径，不是缺少 OCCT 已支持的实体实现。连续性 >=2 才进入的 BSpline knot removal 是可选配置行为，不计入默认实体覆盖缺口。 |
| 网格几何判定 | `ModelHealer::heal` 的三角形删除/方向统一/孤点清理，以及 `GeomTool` 的有限差分切向与 `1e-12` 守卫均存在于 Rust 源码；全仓调用点核对显示它们当前只由自身测试/模块调用，未进入 `IncrementalMesh::perform` 主路径。主路径的 `heal_self_intersecting_wires` 调用 `FaceChecker::perform`。 | 这些 helper 是 API/局部行为差异，但尚不能认定为生产网格输出缺口。本轮未改写其行为。主流程中的额外退化/自交判断需按对应真实输入基线逐项核验后再计入移植量。 |
| 圆角/倒角角点路径 | `perform_more_three_corner/mod.rs` 将 `PerformMoreThreeCorner` 的 15 个阶段（`ChFi3d_Builder_CnCrn.cxx:1237-3927`）逐段标为 ported；corner traits 有实现；`occt-topology/src/brep_tool/uv_parameter.rs` 已实现 point-representation 与 edge fallback | 检查到的角点和顶点表示路径已有 Rust 实现。`builder/corner_ops.rs:131` 等注释仍称未移植，与实际模块冲突，属于过期注释；不将整段算作待移植量。仍需用真实几何门禁确认对齐。 |
| HLR 隐藏线 | `occt-hlr/src/contap/the_search.rs` 标明精确曲线—曲面相交及圆柱相关搜索分支未移植。`hlrbrep_inter_csurf.rs` 标明的无限挤出/旋转/偏置面界限分支，在该 HLR adaptor 的有限面界条件下不可达；`hlrbrep_data/mod.rs` 明确该类自身已移植完 | HLR 主数据结构已齐，剩余主要在 Contap/相交边界；不能泛化成整个 HLR data path 未完成。 |
| 消息与进度设施 | `occt-foundation/src/message/mod.rs` 的消息 API 是 `eprintln!` shim；`progress_scope!` 只构造进度对象，未把其传入/推进主体工作 | 不具备 OCCT Message/Progress 的行为、取消与调用链语义。 |
| 可视化 / Draw | `occt-visual/src/viz_scene/mod.rs`、`render_svg.rs` 及 `occt/src/draw/mod.rs` 明确是 Rust 侧自建实现，并非 OCCT 对应模块移植 | 只能作为 lite/工具层，不能算 OCCT Visualization/Draw 的忠实移植。 |

## 缺口分类与优先级

1. **网格**：目前确认的三角级 healer / 几何导数 helper 不在 `IncrementalMesh::perform` 主调用链；不应据此直接改生产算法。继续核对 FaceChecker/退化输入及既有真实网格基线。
2. **STEP 窄缺口**：faceted wire `POLY_LOOP` 写出与退化闭合 `TRIMMED_CURVE` 分支本轮已实现；assembly `SRRReversed` 之前已在 NAUO 路径实现。IGES 已对照的默认实体分派不列为新增移植项。
3. **保留产品级边界说明**：HLR、消息/进度、Draw/Visualization 当前存在可见的功能边界；它们和几何算法差异分开跟踪。

## 计数口径

当前 `rg -n "UNPORTED" crates -g "*.rs"` 命中 541 行；同范围内 `todo!` / `unimplemented!` 宏扫描为 0 行。这包括源码、示例和测试中的 Rust 文件。541 不是 541 个用户可见缺陷：它混有源码说明、不可达分支、调试/诊断能力及未接入调用方的成员。缺口状态应以具体函数的控制流、调用方和既有几何/格式基线判定。静态扫描也无法发现没有注释的错误算法，因此本清单只记录可以从实现直接证实的事项。

## 剩余移植量粗估

估算单位是 OCCT C++ 源码**非空有效行**，另列预期 Rust 改动量。本轮对照 OCCT `IGESToBRep` 的实际 type dispatch 后，撤销“IGES 500–1,500 行实体覆盖缺口”估值：默认已支持的实体分派已实现，fallback 语义也一致。

| 本轮指定部分 | OCCT 有效行（待移植） | 预计 Rust 修改量 | 依据与不确定性 |
|---|---:|---:|---|
| STEP 实体/拓扑转换窄缺口 | **本轮已实现** | **本轮约 60–100 行 Rust** | Faceted `POLY_LOOP`（`TopoDSToStep_MakeStepWire.cxx:96-162`）及退化闭合 `TRIMMED_CURVE`（`StepToGeom.cxx:2466-2480`）已补齐；SRR 反向 placement 之前已在 NAUO 路径实现。OCCT 源码对照范围约 100–300 行有效代码。 |
| STEP 字符页表 + CAF 元数据（当前纳入） | **约 300–800** | **约 500–1,400** | 字符页表（`clean_text.rs`）+ reader/writer 侧 layer/style/material/SHUO 绑定。上沿包含把 STEP 实体、assembly occurrence 与 XCAF 标签贯通及序列化；AP242 GDT / views / generic metadata 不计入。先以现有 BRepModel/XcafDocument/Writer entity table 为边界，不新增平行的文档模型。 |
| IGES 默认实体覆盖 | **0 已确认** | **0** | 已对照 `IGESToBRep.cxx:128-350` 的 basic/topo curve、surface、BRep 类型集合；不代表 IGES 所有非几何子系统/属性均已全覆盖。 |
| 网格行为差异对齐 | **0–100，尚无确认的主流程改动量** | **0–250，待基线核验** | Rust-only 三角清理和有限差分/守卫 helper 当前不在 `IncrementalMesh::perform` 主链。100 行上沿只预留给真实网格基线揭示的生产分支差异，不是已确认缺口。906 行是复核源码规模，不是待重写量。 |
| Fillet/chamfer corner | **0 已确认** | **0–300** | `PerformMoreThreeCorner` 的 15 个阶段均有对应模块；corner trait 有实现，顶点 UV 查询也已实现。上沿只是对照既有真实几何时发现未标注差异的预留，并非已知缺口。 |
| **指定范围合计（含新纳入的 STEP 元数据）** | **约 300–900 行** | **约 560–1,800 行（STEP 几何两项已完成）** | 含 300–800 行交换元数据估算、0–100 行网格主流程待核验预留、0–300 行 fillet/chamfer 对照预留；后两者不是确认的代码缺口。 |

字符页表、SHUO/材质/图层样式现已纳入本轮估算。实现边界限定为现有 `BRepModel` / `XcafDocument` 和 STEP entity table；样式挂接到解析到的几何或 NAUO occurrence，装配路径用既有 `ModelLabel::Reference` 树表达。完整 OCCT Visualization + Draw、AP242 GDT 和通用产品元数据不在此范围。Rust 代码量不与 C++ 行数一比一。

## 本轮推进

- STEP CAF 图层读写已接通可解析项：实体到标签绑定前移到属性 pass 之前；`PRESENTATION_LAYER_ASSIGNMENT.AssignedItems` 对可解析项建立 XCAF layer link，模型级 writer 输出颜色与所有 XCAF layer links。图层 writer 的 assignment 当前指向 shape representation entity。
- STEP 字符页表已补 ISO 8859-1…9 的高位字符映射，`\P{A-I}\` / `\S\` 现按页解码；未定义字节按 OCCT 约定替换成 `?`。
- CAF Reader 已按 `StepAssembly` 建立 component labels，并保留 NAUO id；SHUO 的 upper/next usage 映射到 component labels 后创建 XCAF graph；`ShapeTool::get_shuo_instance` 现沿 SHUO 父子链累计 occurrence location。材料读取现通过 property-definition/representation 链找到产品并 `SetMaterial`，可读取 `DENSITY_MEASURE`。
- CAF writer 颜色输出也改走预修复一致的模型级 writer；目前输出 shape-level surface color，subshape/curve styles 仍待完整表达。
- 未映射的 layer item 不会退化成整件 shape 绑定。CAF Writer 对 assembly 文档现使用 `StepAssembly` 写 NAUO placement，并用 occurrence label ↔ entity ID 映射写 SHUO complex entity；产品定义的颜色及图层 assignment 也挂到相应产品表示。装配 occurrence 样式覆盖已从 SHUO 图写出，并关联对应 occurrence 的转换上下文；子装配自身直接几何也尚未并入 placeholder shape。
- 经典材料 writer/reader 现传递 designation 名称、说明及 `DENSITY_MEASURE` 数值；通用密度单位/类型描述、visual material 纹理/alpha mode 序列化仍待实现。

## 本轮验证

- `cargo check --manifest-path crates/occt-exchange/Cargo.toml --offline`：通过（现有 88 条 warning）。
- 既有 `actor_writectx_swept_offset_parity`：FacetedBrep 写出成功，生成文件含 6 个 `POLY_LOOP` 与 `FACETED_BREP`；整个例子在后续既有 `t7_compsolid` 场景以 `transfer RetFail` 退出，故不能视为全例通过。
- `git diff --check`：通过。

## 工作区限制

审查时存在未提交的 STEP、IGES、ShapeFix 与 OCCT probe 修改。审查以当前磁盘内容为准，没有重置或整理这些修改；它们的行为尚未在本次任务中重新运行基线验证。因此涉及这些文件的结论表示源码当前暴露的实现状态，不代表干净提交上的最终结果。
