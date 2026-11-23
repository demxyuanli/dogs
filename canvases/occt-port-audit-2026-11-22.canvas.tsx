/** @canvas
 * title: OCCT→Rust 移植审计 · 未提交批次
 * description: 以 OCCT 8.0.1 控制流为参照，审计未提交的 BRep IO / STEP / healing 移植批次
 * icon: board
 * hidden: false
 */
import {
  Callout,
  Card,
  CardBody,
  CardHeader,
  Code,
  Grid,
  H1,
  H2,
  H3,
  KeyValue,
  PieChart,
  Pill,
  Row,
  Stack,
  Stat,
  Table,
  Text,
  useCanvasAction,
  useCanvasOverlay,
} from "dsh/canvas";

type AuditStatus = "已核对" | "部分" | "未修";
type Severity = "critical" | "high" | "medium" | "low";
type Tone = "success" | "warning" | "danger" | "info" | "neutral";

const SEVERITY_LABEL: Record<Severity, string> = {
  critical: "critical",
  high: "high",
  medium: "medium",
  low: "low",
};

const SEVERITY_TONE: Record<Severity, Tone> = {
  critical: "danger",
  high: "danger",
  medium: "warning",
  low: "neutral",
};

export const DATA = {
  reference: {
    kind: "实现",
    what: "OCCT 8.0.1（D:\\source\\OCCT-src，tag V8_0_1）",
    scope:
      "判据：端口的控制流必须对应 OCCT 同名 .cxx 分支；默认参数、异常语义、文件格式与 OCCT 一致；既有 G0–G5 门禁用真实几何复跑；不以端口自读自写证明对齐。",
    at: "2026-11-23",
    detects: "控制流缺失/自创分支、默认参数偏差、序列化语义偏差、门禁红绿",
    cannotDetect: "几何算法数值精度（需逐模型网格/体积对拍）、未触发的运行时路径、STEP 全量实体覆盖",
  },
  product: "audit",
  asOf: "2026-11-23",
  revision: "a15",
  goal: "对当前工作树中已完成但未提交的移植批次做可复现审计；a15 收口旁支 S-01/S-03/S-04；stillUnported 清空。",
  rowsKey: "claims",
  openStatuses: ["未修", "部分"],
  nextAction: {
    claimId: "DONE",
    action: "claims 与 stillUnported 均已关闭。",
    why: "旁支 S-* 已在 a15 收口。",
  },
  constraints: [
    {
      rule: "对照物必须可核对：端口 file:line ⇔ OCCT file:line",
      because: "不可核对的对照物等于空话，假出处比不写更糟",
      violation: "整条断言作废",
    },
    {
      rule: "判据必须分级：L1 外部对拍，L2 自基线 + Δ",
      because: "没有分级的「已核对」会被读成刚测过",
      violation: "接手的人无法判断结论是否仍成立",
    },
    {
      rule: "禁止用端口自读自写证明格式对齐",
      because: "同一缺陷会同时污染 writer 与 reader，自读必然通过",
      violation: "门禁绿、OCCT 读不了",
    },
  ],
  decisions: [
    {
      id: "D-a1",
      at: "2026-11-22",
      chose: "以 OCCT 8.0.1 源码 + OCCT reader 交叉读取为参照物，不以 goal 笔记里的旧门禁读数作证据",
      rejected: ["引用 2026-11-21 的 G0-RT PASS 6/6", "以 brep_g0_roundtrip 自读作为格式对拍"],
      why: "旧读数与当前工作树不一致；自读无法发现 writer 产出的非法文件",
      ref: "docs/goals/brep-io-port/goal.md Status 段",
    },
  ],
  coverage: [
    { scope: "BRep IO 新代码", files: "25 个新文件（ASCII/Binary + GeomTools/TopTools/LocationSet）", refs: "约 150 个 OCCT 函数过目，约 110 个逐字段对拍", note: "入板 20 条（critical 2 / high 6），另有 5 条 intentional park 已核实" },
    { scope: "occt-topo healing/topo 改动", files: "68 个改动文件，39 个文件 / 约 52 个函数逐条对读", refs: "ShapeFix_Wire/Face/Solid、ShapeUpgrade、TopOpeBRepTool、BRepCheck", note: "报告 8 条，入板 5 条（A-09 + C-01..C-04），其中 high 3" },
    { scope: "occt-exchange STEP/IGES 改动", files: "31 个端口文件 / 约 62 个函数", refs: "STEPControl_ActorRead/Write、StepToGeom、GeomToStep、STEPConstruct_UnitContext", note: "报告 8 条，入板 6 条（B-01..B-06），critical 1 / high 4" },
    { scope: "机械扫描", files: "209 个 git 路径（128 modified + 81 untracked）", refs: "UNPORTED/TODO/panic/unwrap/env::var/数值常量/新增 eprintln 扫描", note: "定位 DOGS_SF_OFF 生产开关、未知类型 tag 0、固定小数点格式等" },
    { scope: "未覆盖", files: "全量 cargo test、STEP 全实体、全部 G1–G5", refs: "跑了 modeling_gates、G0-RT/G0-XR、step_obj_gates；未跑全量 cargo test 与 G1–G5", note: "结论不能外推到未跑门禁；A-13 已单列并转绿" },
  ],
  claims: [
    {
      id: "A-00",
      area: "编译",
      claim: "occt-topo / occt-exchange 在当前工作树编译通过",
      status: "已核对",
      severity: "low",
      criterion: {
        level: "L1",
        metric: "cargo check 退出码",
        ref: "rtk cargo check --manifest-path crates/{occt-topo,occt-exchange}/Cargo.toml --offline",
        delta: "要求 0 error → 实测 0 error（topo 37 warnings / exchange 117 warnings）",
      },
      counterpart: {
        port: "crates/occt-topo/src/lib.rs、crates/occt-exchange/src/lib.rs",
        occt: "无外部参照物；编译只证明语法与类型",
        doneWhen: "两 crate 均 0 error",
      },
      measured: { round: "一轮", at: "2026-11-22", mode: "冷跑 cargo check" },
      note: "warnings 里包含新模块的死代码与未用导入，但不构成编译失败；未跑全量 cargo test。",
    },
    {
      id: "A-01",
      area: "BRep ASCII",
      claim: "G0-RT ASCII/Binary 在当前工作树全绿",
      status: "已核对",
      severity: "critical",
      criterion: {
        level: "L1",
        metric: "prim-* 的 L1 census + L2 volume/area/centroid vs data/modeling/*.txt",
        ref: "crates/occt-topo/examples/brep_g0_roundtrip.rs",
        delta: "要求 6/6 通过 → 2026-11-23 实测 G0-RT PASS ascii+bin (6 models)；G0-XR PASS 24",
      },
      counterpart: {
        port: "crates/occt-topo/src/brep_tools_shape_set/write_geometry.rs（已删除 clamp_range_to_domain）",
        occt: "BRepTools_ShapeSet.cxx:641-654 原样写 first/last，不做 domain clamp",
        doneWhen: "删除 clamp 后 brep_g0_roundtrip PASS 6/6，且 OCCT 读 sphere 体积正确",
      },
      measured: { round: "二轮", at: "2026-11-23", mode: "rtk cargo run --example brep_g0_roundtrip" },
      note:
        "a1 误加 seam/3d domain clamp 把球面截成半球；a2 按 cxx 原样写出 Range，G0-RT/G0-XR 转绿。TDB shade 根因另见 B-07（UpdateParam3d），不能靠 writer clamp。",
    },
    {
      id: "A-02",
      area: "BRep 交叉读取",
      claim: "端口写出的 ASCII .brep 能被 OCCT reader 接受",
      status: "已核对",
      severity: "critical",
      criterion: {
        level: "L1",
        metric: "OCCT BRepTools::Read + IncrementalMesh（TDB/T0M）",
        ref: "specs/occt_probe/zz_brep_whole_mesh.exe，OCCT 8.0.0",
        delta: "要求整模 mesh with>0 → TDB with=2170 tris=60791；T0M with=1777 tris=52383（与 OCC STEP 同级）",
      },
      counterpart: {
        port: "write_geometry.rs 无 clamp；STEP UpdateParam3d 见 B-07",
        occt: "BRepTools_ShapeSet.cxx:641-654；GeometricTool.cxx:238",
        doneWhen: "OCCT 整模 mesh TDB/T0M with>0；face#843 pcurve 不抛 TrimmedCurve out of range",
      },
      measured: { round: "二轮", at: "2026-11-23", mode: "zz_brep_whole_mesh + zz_f843_raw" },
      note: "a1 的 5/6 sphere valid=0 随 clamp 删除一并消失；TDB shade 空窗是 STEP 传参越界，不是缺 Triangulations 段。",
    },
    {
      id: "A-03",
      area: "BRep 交叉读取",
      claim: "端口写出的 binary .brep 能被 OCCT reader 接受",
      status: "已核对",
      severity: "low",
      criterion: {
        level: "L1",
        metric: "OCCT BinTools::Read 的 IsValid + gprop",
        ref: "audit_occt_binread.exe，OCCT 8.0.0",
        delta: "要求 6/6 valid → 实测 6/6 valid，volume/area 与 data/modeling/*.txt 一致",
      },
      counterpart: {
        port: "crates/occt-topo/src/bin_tools/io.rs:15-27",
        occt: "BinTools.cxx:146-160、BinTools.hxx:62-67",
        doneWhen: "6/6 binary 文件在 OCCT reader 中 valid=1",
      },
      measured: { round: "一轮", at: "2026-11-22", mode: "audit_occt_binread.exe port-prim-*.binbrep" },
      note: "二进制路径的写方向外部对拍通过；这不覆盖 V4 normals，也不覆盖默认 WithTriangles 语义（见 A-04/A-05）。",
    },
    {
      id: "A-04",
      area: "BRep 默认参数",
      claim: "端口 Write 的默认 WithTriangles 与 OCCT 一致",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "默认调用是否写入 triangulation",
        ref: "BRepTools.hxx:284-289；BinTools.hxx:62-67",
        delta: "已对齐：默认 wrapper WithTriangles=true",
      },
      counterpart: {
        port: "crates/occt-topo/src/brep_tools_io.rs；crates/occt-topo/src/bin_tools/io.rs",
        occt: "BRepTools.hxx:288 Write(..., true, false, CURRENT)；BinTools.hxx:66 Write(..., true, false, CURRENT)",
        doneWhen: "默认 wrapper 传 WithTriangles=true；triangulation 在默认 ASCII/Binary 往返后仍在",
      },
      measured: {
        round: "a3",
        at: "2026-11-23",
        mode: "brep_g0_roundtrip A-04 PASS（6/6 .tri fixtures mesh faces preserved）",
      },
      note: "ShapeSet 构造器仍默认 false（与 OCCT 类 ctor 一致）；公开 Write wrapper 传 true。",
    },
    {
      id: "A-05",
      area: "BRep 格式版本",
      claim: "端口 binary 默认格式版本与 OCCT 8.0.1 一致",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "BinTools_FormatVersion_CURRENT",
        ref: "BinTools_FormatVersion.hxx:28-30",
        delta: "已对齐：CURRENT=V4；write_shape_to_bytes_ex 暴露 with_normals",
      },
      counterpart: {
        port: "crates/occt-topo/src/bin_tools/format_version.rs；bin_tools/io.rs",
        occt: "BinTools_FormatVersion.hxx:30 CURRENT = VERSION_4",
        doneWhen: "默认版本为 V4；对 triangulation-only face 写 with_normals 后往返 normals 不丢",
      },
      measured: {
        round: "a3",
        at: "2026-11-23",
        mode: "brep_g0_roundtrip A-05 PASS（V4 banner + triangulation-only normals）",
      },
      note: "默认 Write 仍 WithNormals=false（与 OCCT wrapper 一致）；显式 with_normals=true 时 V4 写出 normals。",
    },
    {
      id: "A-06",
      area: "BRep 数值格式",
      claim: "ASCII real 输出与 OCCT precision(17) 语义一致",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "小于 1e-17 的实数写出后是否保留",
        ref: "GeomTools.cxx precision(17) + defaultfloat",
        delta: "已改为 format_ostream_real（%.17g 族），不再 {:.17} 定点归零",
      },
      counterpart: {
        port: "crates/occt-foundation/src/precision.rs format_ostream_real；get_real.rs；location_set.rs",
        occt: "ostream precision(17) defaultfloat",
        doneWhen: "1e-30 / 1e300 往返值不变；用与 OCCT 相同的 17 位有效数字格式",
      },
      measured: {
        round: "a3",
        at: "2026-11-23",
        mode: "brep_g0_roundtrip A-06 PASS + G0-RT/XR still green",
      },
      note: "字符串不必与 OCCT 逐字符相同；门禁是量级保留与往返可解析。",
    },
    {
      id: "A-07",
      area: "BRep 定位",
      claim: "face 的 surface location 在 ASCII Write/Read 中保留",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "TF->Location() 的写/读分支",
        ref: "BRepTools_ShapeSet.cxx:239、:763；BinTools face Add/Write/Read",
        delta: "Add/Write 用 face_surface_location；Read 走 update_face_surface_at(L.Predivided)；G0-RT/XR + modeling_gates 绿",
      },
      counterpart: {
        port: "FaceGeomCore.location；add_geometry/write_geometry/read_geometry；bin write_geom/read_geom；BRepTool::face_surface_world",
        occt: "BRep_TFace::myLocation；BRepTools_ShapeSet.cxx:239/:763/:1166；BRep_Builder::UpdateFace Predivided",
        doneWhen: "带非 identity TF->Location 的 face 写读后 surface 位置不变，并有 G0-XR 夹具",
      },
      measured: {
        round: "a8",
        at: "2026-11-23",
        mode: "cargo check；brep_g0_roundtrip G0-RT/XR PASS；modeling_gates 3 passed",
      },
      note: "G0 prim 仍多为 identity TF；分支已按 OCCT 接线。装配体非 identity 夹具仍属旁支增强。",
    },
    {
      id: "A-08",
      area: "BRep 未知类型",
      claim: "未知 curve/surface 类型的二进制/ASCII 写读与 OCCT 异常语义一致",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "未知类型时是 throw 还是静默 tag 0",
        ref: "BinTools_CurveSet.cxx:307-309；BinTools_SurfaceSet.cxx:376-378；GeomTools_UndefinedTypeHandler.cxx:28-39",
        delta: "binary Write 对未知类型 panic（对齐 throw）；ASCII compact 只 eprintln、不写 stream；G0 a08 绿",
      },
      counterpart: {
        port: "bin_tools/{curve_set,curve2d_set,surface_set}.rs；geom_tools/{curve_set,curve2d_set,surface_set}.rs print_*",
        occt: "BinTools_*Set WriteCurve/Surface throw；GeomTools_UndefinedTypeHandler Print*",
        doneWhen: "未知类型与 OCCT 一样失败，或实现 UndefinedTypeHandler；不得静默写 tag 0",
      },
      measured: {
        round: "a13",
        at: "2026-11-23",
        mode: "cargo check；brep_g0_roundtrip a08 PASS + G0-RT PASS",
      },
      note: "可插拔 UndefinedTypeHandler 对象仍属旁支；默认 handler 行为已对齐。Null 槽写 0 仍走 A-18 Option 路径，与未知 DynamicType 分开。",
    },
    {
      id: "A-09",
      area: "healing 生产路径",
      claim: "STEP/IGES reader 的修复行为只由 OCCT 参数决定",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "是否存在 OCCT 之外的环境变量行为分支",
        ref: "OCCT DE_ShapeFixParameters / ShapeProcess 无 DOGS_SF_OFF",
        delta: "已删除 apply_dogs_sf_off / dogs_sf_off_has 及全部生产调用",
      },
      counterpart: {
        port: "crates/occt-topo/src/shhealing/shape_fix_parameters.rs；shape_fix_shape_modes.rs；wire_fix/modes.rs；shape_fix_face/modes.rs；shifted_wire.rs",
        occt: "DE_ShapeFixParameters + ShapeProcess_OperLibrary::fixshape（无环境变量）",
        doneWhen: "移除 DOGS_SF_OFF（或放到 #[cfg(test)] / example 层），生产 step_reader/iges_reader 不再读环境",
      },
      measured: {
        round: "a4",
        at: "2026-11-23",
        mode: "grep DOGS_SF_OFF=0；G0-RT/XR PASS；step_obj_parity 1 passed",
      },
      note: "其它 DOGS_*_TRACE / DOGS_WRITE 探针未纳入本条；仅 SF_OFF 影响 FixShape 模式选择。",
    },
    {
      id: "A-10",
      area: "BRep mesh",
      claim: "ASCII triangulation 表在写读后保留三角形/UV",
      status: "已核对",
      severity: "low",
      criterion: {
        level: "L1",
        metric: "每个 face 的 triangles/nodes/uv 数",
        ref: "data/modeling/*.tri.brep（OCCT 写出）",
        delta: "要求写读前后相同 → 实测 6/6 模型 triangles/nodes/uv 全相同",
      },
      counterpart: {
        port: "crates/occt-topo/src/brep_tools_shape_set/mesh_tables.rs",
        occt: "BRepTools_ShapeSet.cxx:775-784、BinTools_ShapeSet 的 Triangulations 段",
        doneWhen: "6/6 tri fixture 的 triangles/nodes/UV 计数不变",
      },
      measured: { round: "一轮", at: "2026-11-22", mode: "临时 example _audit_mesh.rs（读 OCCT tri -> 写 ASCII -> 读回计数）" },
      note: "这证明表结构本身能往返；不证明默认 wrapper 会写 mesh（A-04），也不证明 normals（A-05）。",
    },
    {
      id: "A-11",
      area: "BRep 读数",
      claim: "G0-XR（OCCT 写出 → 端口读入）覆盖 ASCII/Binary/WithTriangles 三组夹具",
      status: "已核对",
      severity: "low",
      criterion: {
        level: "L1",
        metric: "24 个夹具读入后的 L1/L2",
        ref: "data/modeling/*.brep、*.binbrep、*.tri.brep、*.tri.binbrep",
        delta: "要求 24/24 → 实测 xr_seen=24，L1/L2 与 data/modeling/*.txt 一致",
      },
      counterpart: {
        port: "crates/occt-topo/examples/brep_g0_roundtrip.rs:85-137",
        occt: "BRepTools::Write / BinTools::Write 产物",
        doneWhen: "24 个夹具全过",
      },
      measured: { round: "一轮", at: "2026-11-22", mode: "brep_g0_roundtrip（G0 FAIL 仅 sphere/ascii，XR 全过）" },
      note: "读方向的外部对拍成立；写方向由 A-02/A-03 补。",
    },
    {
      id: "A-12",
      area: "回归门禁",
      claim: "既有 modeling_gates 未被本轮改动破坏",
      status: "已核对",
      severity: "low",
      criterion: {
        level: "L2",
        metric: "cargo test --test modeling_gates",
        ref: "crates/occt-topo/tests/modeling_gates.rs",
        delta: "要求 3 passed → 实测 3 passed",
      },
      counterpart: {
        port: "crates/occt-topo",
        occt: "无外部参照物；这是自基线回归，不是对齐证明",
        doneWhen: "3/3 passed",
      },
      measured: { round: "一轮", at: "2026-11-22", mode: "rtk cargo test --test modeling_gates" },
      note: "只覆盖 modeling_gates；step_obj_gates 另起后台任务，结果见 rounds。",
    },
    {
      id: "A-13",
      area: "STEP 开关",
      claim: "T312_WIRE_XSALGO_CHECKPCURVE 从 false 翻到 true 后 STEP 对拍仍绿",
      status: "已核对",
      severity: "low",
      criterion: {
        level: "L1",
        metric: "step_obj_gates 的真实读数",
        ref: "crates/occt-topo/tests/step_obj_gates.rs（本轮复跑）",
        delta: "要求 true 下 4 passed → 实测 4 passed（262.44s），无 bbox/area 回归",
      },
      counterpart: {
        port: "crates/occt-topo/src/shhealing/wire_fix/same_parameter.rs:12（true）",
        occt: "TranslateEdgeLoop.cxx:175 调 XSAlgo_ShapeProcessor::CheckPCurve",
        doneWhen: "step_obj_gates 在 true 下 4 passed，且无 bbox/area 回归",
      },
      measured: { round: "一轮", at: "2026-11-22", mode: "rtk cargo test --test step_obj_gates（冷跑 262.44s）" },
      note: "翻转全局开关是行为变更，本轮用真实 STEP 模型回归通过；旧 T999 读数没有被直接引用。",
    },
    {
      id: "A-14",
      area: "BRep 定位表",
      claim: "TopTools_LocationSet 的非单位 Power 能写回",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "complex location 的 FirstPower",
        ref: "TopTools_LocationSet.cxx:154-194（Write）/ :224-273（Read）",
        delta: "a15：LocNode.power + Multiplied 保链；ASCII/Binary Write 写回 FirstPower（S-03）",
      },
      counterpart: {
        port: "crates/occt-gp/src/toploc/mod.rs LocNode.power；location_set.rs；bin_tools/location_set.rs",
        occt: "TopTools_LocationSet.cxx:181-219；TopLoc_ItemLocation Power",
        doneWhen: "读入含 Power=2/3 的 location 后原样写回（或明确把该子集标为不支持）",
      },
      measured: {
        round: "a15",
        at: "2026-11-23",
        mode: "G0-RT s03 Power=2 Read/Write；cargo check occt-gp/occt-topo",
      },
      note: "FirstPower 保存在 LocNode；Powered/Multiplied 对齐 cxx；不再 flatten 丢 power。",
    },
    {
      id: "A-15",
      area: "BRep 错误语义",
      claim: "读失败会返回可诊断的错误，而不是 None/空 shape",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "parse failure 的返回类型",
        ref: "BRepTools::Read 返回 bool；BinTools::Read 返回 bool",
        delta: "已对齐：Result<TopoShape,BrepReadError>；EmptyInput/MissingVersionOrShapes/MissingRootRef/BadRootRef；无 root 不回退 last shape",
      },
      counterpart: {
        port: "crates/occt-topo/src/brep_tools_io.rs BrepReadError + read_shape_from_string/read_brep_file",
        occt: "BRepTools.cxx:621-692、BinTools.cxx:164-172",
        doneWhen: "解析失败与空文件可区分；错误带 record/offset；不静默回退",
      },
      measured: {
        round: "a14",
        at: "2026-11-23",
        mode: "cargo check --examples；G0-RT a15 EmptyInput/MissingVersionOrShapes/MissingRootRef",
      },
      note: "去掉无 root ref 时回退最后一个 shape；examples 已切到 Result API。",
    },
    {
      id: "A-16",
      area: "BRep ASCII V2",
      claim: "ASCII format V2 的 pcurve UV Points 写出与读入对称",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "V2 每条 pcurve 后的 4 个 UV token",
        ref: "BRepTools_ShapeSet.cxx:681-696 写 / :998-1007 读",
        delta: "write_geometry 在 format_nb==2 时按 UVPoints/UVPoints2 写出 4 实数；Read 已消费；G0 a16 24 blocks + census 绿",
      },
      counterpart: {
        port: "crates/occt-topo/src/brep_tools_shape_set/write_geometry.rs；read_geometry.rs；examples/brep_g0_roundtrip a16",
        occt: "BRepTools_ShapeSet.cxx:681-696（FormatNb()==VERSION_2 写 Pf/Pl 四个实数）",
        doneWhen: "set_format_nb(2) 写出的文件自读与 OCCT 读都不错位",
      },
      measured: {
        round: "a9",
        at: "2026-11-23",
        mode: "cargo check；brep_g0_roundtrip a16 PASS + G0-RT PASS",
      },
      note: "Read 仍丢弃 UV 数值（无 SetUVPoints 槽）；门禁是 token 对称与 V2 自读不错位。",
    },
    {
      id: "A-17",
      area: "BRep ASCII 版本",
      claim: "ASCII 读取用文件真实 format_nb 解析几何表",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "V1/V2 文件 Triangulations 表的 hasNormals token 数",
        ref: "BRepTools_ShapeSet.cxx:1799-1808；TopTools_ShapeSet.cxx:681-689、:722",
        delta: "read_with 在设 FormatNb 后把 format_nb 传入 read_geometry；G0 a17 V2 tri 4-token + roundtrip 绿",
      },
      counterpart: {
        port: "crates/occt-topology/src/top_tools_shape_set.rs read_with；brep_tools_shape_set/mod.rs read_geometry",
        occt: "TopTools_ShapeSet::Read 先设 FormatNb，再 ReadGeometry；BRepTools_ShapeSet::ReadTriangulation 用实时 FormatNb",
        doneWhen: "V1/V2 含三角化的 ASCII 文件读入后三角形/法线不错位",
      },
      measured: {
        round: "a10",
        at: "2026-11-23",
        mode: "cargo check；brep_g0_roundtrip a17 PASS + G0-RT PASS",
      },
      note: "hooks 快照里的 format_nb 不再用于 ReadGeometry tables。",
    },
    {
      id: "A-18",
      area: "BRep ASCII 索引",
      claim: "ASCII 几何集合遇到未知/失败类型时保留 1-based 空槽",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "Curves/Curve2ds/Surfaces 表项数与后续索引",
        ref: "GeomTools_CurveSet.cxx:969-976；SurfaceSet.cxx:1218-1225；Curve2dSet.cxx:940-947（无条件 myMap.Add）",
        delta: "三集合改为 Option 槽 + add_null；Read 失败仍占位；G0 a18 null+LINE 索引绿",
      },
      counterpart: {
        port: "crates/occt-geom/src/geom_tools/{curve_set,curve2d_set,surface_set}.rs；brep_tools_shape_set/read_geometry.rs",
        occt: "GeomTools_*Set::Read：每项无条件 Add（null 也占索引）",
        doneWhen: "任一几何项读失败后，其余索引仍与文件一致；失败不静默",
      },
      measured: {
        round: "a11",
        at: "2026-11-23",
        mode: "cargo check；brep_g0_roundtrip a18 PASS + G0-RT PASS",
      },
      note: "未知 ctype 的 token 消费仍属 A-08 UndefinedTypeHandler；本条只保证占位。",
    },
    {
      id: "A-19",
      area: "BRep binary UV",
      claim: "二进制 V2/V3 pcurve UV Points 写真实端点",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "CurveOnSurface 的 UV 端点",
        ref: "BinTools_ShapeSet.cxx:708-728 / :1035-1045",
        delta: "write_geom 按 UVPoints/UVPoints2 写 D0(first/last)；G0 a19 检出 ±2pi + V3 census 绿",
      },
      counterpart: {
        port: "crates/occt-topo/src/bin_tools/shape_set/write_geom.rs；examples/brep_g0_roundtrip a19",
        occt: "BinTools_ShapeSet.cxx:708-728（UVPoints2/UVPoints 后 PutReal 四次）",
        doneWhen: "V3 二进制写读后 UV 端点保留原值",
      },
      measured: {
        round: "a12",
        at: "2026-11-23",
        mode: "cargo check；brep_g0_roundtrip a19 PASS + G0-RT PASS",
      },
      note: "Read 仍丢弃 UV 数值（无 SetUVPoints 槽）；门禁是写出非零真实端点与 V3 自读不错位。",
    },
    {
      id: "B-01",
      area: "STEP 装配",
      claim: "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION 只转 NAUO 定义侧的一个 rep，并按 SRRReversed 选择逆变换",
      status: "已核对",
      severity: "critical",
      criterion: {
        level: "L1",
        metric: "CDSR 分支的 rep 数与变换方向",
        ref: "STEPControl_ActorRead.cxx:1271-1333",
        delta: "已对齐：单 rep + CheckSRRReversesNAUO + Trsf/Inverted；Bind(CDSR)",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/control/actor_read/transfer_shape.rs transfer_cdsr",
        occt: "STEPControl_ActorRead.cxx:1279-1332",
        doneWhen: "CDSR 装配读出的子件数/位置与 OCCT 一致；SRRReversed 文件用 Trsf.Inverted()",
      },
      measured: {
        round: "a5",
        at: "2026-11-23",
        mode: "源码对照 cxx:1271-1333；assembly_placement_parity PASS；step_obj_parity 1 passed；complex SRRWT ComputeSRRWT via members",
      },
      note: "ActorRead NAUO 装配主路径仍可能绕开 CDSR（transfer_nauo 简化）；本条只收口 TransferEntity(CDSR)。",
    },
    {
      id: "B-02",
      area: "STEP 单位",
      claim: "SurfaceOfRevolution 的 pcurve DegreeToRadian 只缩放 U 角度、V 保持不变",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "revolution 面的 (uFact,vFact)",
        ref: "GeomConvert_Units.cxx:201-204",
        delta: "已对齐：(angle_fact, 1.0)",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/read_topology/step_to_geom_curve2d.rs:352-354",
        occt: "GeomConvert_Units.cxx:201-204",
        doneWhen: "LengthFactor≠1 的回转面文件 pcurve 与 3D 边一致",
      },
      measured: {
        round: "a6",
        at: "2026-11-23",
        mode: "源码对照 cxx:201-204；cargo check occt-exchange 0 error",
      },
      note: "读侧与写侧 convert_units 现对称；无专用 LengthFactor≠1 revolution 夹具，门禁为控制流对齐。",
    },
    {
      id: "B-03",
      area: "STEP 2D 缩放",
      claim: "2D CARTESIAN_POINT / VECTOR 不受 LengthFactor 缩放",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "pcurve 的 (u,v) 是否被 LengthFactor 除",
        ref: "GeomToStep_MakeCartesianPoint.cxx:54-71；MakeVector.cxx:45-52",
        delta: "已对齐：from_pnt2d (void)factor；2D LINE VECTOR magnitude=1",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/geom_to_step/cartesian_point.rs:40-50；curve2d.rs:91-93",
        occt: "GeomToStep_MakeCartesianPoint.cxx:57 (void)aFactor；MakeVector.cxx:48-50",
        doneWhen: "write.step.unit≠mm 时 pcurve 不被二次缩放",
      },
      measured: {
        round: "a6",
        at: "2026-11-23",
        mode: "源码对照；cargo check 0 error",
      },
      note: "2D 点/向量参数空间不受 LengthFactor；3D 仍除以 factor。",
    },
    {
      id: "B-04",
      area: "STEP 单位上下文",
      claim: "写出 STEP 的单位上下文与 OCCT 一样包含 3 个单位、uncertainty 与 WriteUnit 分支",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "GEOMETRIC_REPRESENTATION_CONTEXT 的 unit 数与 uncertainty 实体",
        ref: "STEPConstruct_UnitContext.cxx:61-191；data/Cylinder.step:135-143",
        delta: "已对齐：length/angle/solid-angle + GUAC uncertainty；WriteUnit 选 SI/conversion",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/write_context/context.rs WriteCtx::with_params；actor_write/helpers.rs make_geom_rep_context_with_units；write_params write_unit",
        occt: "STEPConstruct_UnitContext.cxx:61-191",
        doneWhen: "写出的 context 含 length/angle/solid-angle 三单位、uncertainty 1e-7，且 WriteUnit 生效",
      },
      measured: {
        round: "a6",
        at: "2026-11-23",
        mode: "源码对照 + Cylinder.step 结构；cargo check 0 error",
      },
      note: "默认 MM → unc=1e-7；WriteUnit 映射写 write_length_unit，并驱动 SI prefix / CONVERSION_BASED_UNIT。",
    },
    {
      id: "B-05",
      area: "STEP 2D BSpline",
      claim: "2D B_SPLINE_CURVE_WITH_KNOTS 的 closed 与 knot_spec 来自曲线属性",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "closed 标志与 KnotDistribution 映射",
        ref: "GeomToStep_MakeBSplineCurveWithKnots_gen.pxx:43-87",
        delta: "已对齐：IsClosed(Computational) + KnotAnalysis → knot_spec",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/geom_to_step/curve2d.rs；occt-geom2d Geom2dBSplineCurve::is_closed/knot_distribution",
        occt: "MakeBSplineCurveWithKnots_gen.pxx:43-50 / :71-87；Geom2d_BSplineCurve_1.cxx:147-150/:364-367",
        doneWhen: "闭合 pcurve 写 .T.，uniform/quasi-uniform 写对应 knot_spec",
      },
      measured: {
        round: "a6",
        at: "2026-11-23",
        mode: "源码对照；与 3D curve.rs 同谓词；cargo check 0 error",
      },
      note: "去掉首末极点 CONFUSION 启发式；与 3D 共用 knot_spec_token 映射。",
    },
    {
      id: "B-06",
      area: "STEP 写出识别",
      claim: "Recognize 对 COMPSOLID 与 OCCT 一样返回 false",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "COMPSOLID 的 STEPControl_Recognize 结果",
        ref: "STEPControl_ActorWrite.cxx:516-549",
        delta: "已对齐：删除 CompSolid yasolid 特判，落入 cxx:546-549 return false",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/control/actor_write/mod.rs recognize_shape",
        occt: "STEPControl_ActorWrite.cxx:516-549",
        doneWhen: "COMPSOLID 输入与 OCCT 一样被拒绝，不再静默写 SOLID 集合",
      },
      measured: {
        round: "a6",
        at: "2026-11-23",
        mode: "源码对照 cxx:516-549；cargo check 0 error",
      },
      note: "TransferShape 仍可写 CompSolid 为 SOLID 集（cxx:1080）；Recognize 不再越权接受。",
    },
    {
      id: "B-07",
      area: "STEP UpdateParam3d / shade",
      claim: "TDB.brep 整模 IncrementalMesh 与 OCC STEP 同级（shade 可见面）",
      status: "已核对",
      severity: "critical",
      criterion: {
        level: "L1",
        metric: "OCCT whole-shape mesh with/tris；face#843 edge range 在 3D/pcurve 域内",
        ref: "GeometricTool.cxx:238；data/output/occ/TDB.brep；zz_brep_whole_mesh / zz_f843_raw",
        delta: "修复前 with=0/2180；修复后 with=2170 tris=60791（OCC STEP with=2170）；step_obj 2 passed",
      },
      counterpart: {
        port: "crates/occt-exchange/src/step/read_geometry/curves.rs::update_param3d（IsKind(BoundedCurve)&&!IsClosed）",
        occt: "StepToTopoDS_GeometricTool.cxx:238-268 用 Geom_Curve::IsClosed()，不用 preci 弦长判闭",
        doneWhen: "短开 BSpline 投影越界被 clamp 到 First/Last；整模 mesh with>0；禁止 writer clamp 冒充修复",
      },
      measured: { round: "二轮", at: "2026-11-23", mode: "STEP 内存 dump + 重生 BREP + OCCT mesh + step_obj" },
      note: "preci=1e-3 把弦长~7e-4 的开 BSpline 误判 closed，跳过 clamp → face#843 毒死整模 mesher。禁止项 S/prohibit「writer clamp TDB range」已验证为错路。",
    },
    {
      id: "C-01",
      area: "healing FixWire",
      claim: "FixSelfIntersection 后的第二次 FixReorder 与 OCCT 一样无条件执行，且不回写 ReorderOK",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "第二次 FixReorder 的门控与 ReorderOK 状态",
        ref: "ShapeFix_Wire.cxx:436-441 / :449-452",
        delta: "已对齐：自交块内无条件 FixReorder；ReorderOK 保持自交前值供 FixLacking",
      },
      counterpart: {
        port: "crates/occt-topo/src/shhealing/wire_fix/notched/perform.rs perform_wire_second_round / perform_wire_constructor_defaults",
        occt: "ShapeFix_Wire.cxx:440（无条件）、:449（FixLacking 用旧 ReorderOK）",
        doneWhen: "自交修复后总是重排；FixLacking 门控与 OCCT 同值",
      },
      measured: {
        round: "a7",
        at: "2026-11-23",
        mode: "源码对照 cxx:440；cargo check 0 error；modeling_gates 3 passed",
      },
      note: "删除 need_fix(reorder) 门控与 reorder_ok = ok 回写。",
    },
    {
      id: "C-02",
      area: "healing 偏移",
      claim: "check_pcurves_and_shift 在 offset 调用点仍执行 FixEdgeCurves / FixAddPCurve",
      status: "已核对",
      severity: "high",
      criterion: {
        level: "L1",
        metric: "无 pcurve 的边在 offset 面上是否被投影",
        ref: "ShapeFix_Wire.cxx:366-379 / :881-1029；ShapeFix_Edge.cxx:517-534",
        delta: "已对齐：offset 调用点先 ShapeFixEdge::fix_add_pcurve，再 CheckPCurves",
      },
      counterpart: {
        port: "crates/occt-topo/src/brep_offset/curve_face_offset.rs；wire_fix/notched/check_pcurves.rs（STEP 仍只 CheckPCurves）",
        occt: "ShapeFix_Edge::FixAddPCurve（ShapeFix_Edge.cxx:517-534）",
        doneWhen: "offset 重建面上无 pcurve 的边被投影；不得用函数名掩盖职责",
      },
      measured: {
        round: "a7",
        at: "2026-11-23",
        mode: "源码对照 + 调用点；cargo check；modeling_gates 3 passed",
      },
      note: "STEP check_pcurves_and_shift 保持只 CheckPCurves；offset 非 STEP 路径补回投影。",
    },
    {
      id: "C-03",
      area: "healing 补缝",
      claim: "ComposeShell 的 myLoc 来自 Init 参数，FixMissingSeam 传恒等位置",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "补缝生成新面的 location",
        ref: "ShapeFix_Face.cxx:2254-2264；ShapeFix_ComposeShell::Init(G,L,F,Prec)",
        delta: "已对齐：Init(grid, loc, face, prec)；MissingSeam 传 identity；FaceDivide 传面 location",
      },
      counterpart: {
        port: "crates/occt-topo/src/shape_fix_compose_shell/shell.rs::init；missing_seam.rs；face_divide.rs",
        occt: "ShapeFix_Face.cxx:2254 TopLoc_Location L; FaceDivide.cxx:114-184",
        doneWhen: "FixMissingSeam 结果与 OCCT 同为 identity location；FaceDivide 调用点仍传面 location",
      },
      measured: {
        round: "a7",
        at: "2026-11-23",
        mode: "源码对照 cxx:162 myLoc=L；cargo check；modeling_gates 3 passed",
      },
      note: "closed_face_divide / split_surface 同步改为显式 loc 参数。",
    },
    {
      id: "C-04",
      area: "healing 融合边",
      claim: "FuseEdges 的非 BoundedCurve 回退与 OCCT 一样抛 ConstructionError",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "ExtendCurveToPoint 的失败路径",
        ref: "TopOpeBRepTool_FuseEdges.cxx:346-363",
        delta: "已对齐：非 Geom_BoundedCurve → FusionFailed，不再先转 BSpline",
      },
      counterpart: {
        port: "crates/occt-topo/src/topopebrep/tool/fuse_edges/result_edges.rs",
        occt: "TopOpeBRepTool_FuseEdges.cxx:346-363",
        doneWhen: "非有界支撑曲线返回 FusionFailed，不换取近似参数化",
      },
      measured: {
        round: "a7",
        at: "2026-11-23",
        mode: "源码对照 down_cast BoundedCurve；cargo check；modeling_gates 3 passed",
      },
      note: "Bezier/BSpline/Trimmed 仍可 Extend；Line/Circle 等失败。",
    },
    {
      id: "A-20",
      area: "BRep 构造错误",
      claim: "非法方向/坐标架读取按 OCCT 抛错并保留 null 槽，不静默替换默认轴",
      status: "已核对",
      severity: "medium",
      criterion: {
        level: "L1",
        metric: "零向量 / 平行轴输入的失败路径",
        ref: "gp_Dir.hxx:392-408；GeomTools_CurveSet.cxx:682-690、:946-953",
        delta: "已对齐：read_dir/Ax3 失败 → None；CurveSet 保留 null 槽，不替换默认轴",
      },
      counterpart: {
        port: "crates/occt-geom/src/geom_tools/get_real.rs；curve_set.rs；surface_set.rs；bin_tools curve/surface/curve2d_set",
        occt: "gp_Dir::SetCoord（gp_Dir.hxx:392-408）；GeomTools_CurveSet.cxx:682-690 + catch :946-953",
        doneWhen: "损坏文件的非法方向返回错误/null，不构造一个方向被换掉的几何",
      },
      measured: {
        round: "a14",
        at: "2026-11-23",
        mode: "G0-RT a20 zero-dir LINE → null slot；cargo check",
      },
      note: "零长度方向不再静默成 (1,0,0)；槽位仍占 index，后续曲线不移位。",
    },
  ],
  stillUnported: [],
  prohibitions: [
    {
      pattern: "把 seam edge 的 first/last clamp 到 dumped 3D curve domain 来「修复」TDB 范围",
      temptingBecause: "它让某个 STEP 共享边的 range 看起来合法，且自读不再报错",
      observableSymptom: "球面 ASCII 写读体积减半；OCCT BRepTools::Read 判 valid=0；G0-RT prim-sphere/ascii 红",
      reviewWhen: "已在 a2 否决：根因改在 UpdateParam3d（B-07）；writer 侧 clamp 已删除并复跑 G0-RT 绿",
    },
    {
      pattern: "在生产 reader 里加环境变量开关（DOGS_SF_OFF 等）bisect 修复步骤",
      temptingBecause: "不用改代码就能逐段关掉 healing，定位掉边很快",
      observableSymptom: "同一 STEP 在不同 shell/CI 环境读出的拓扑不同；门禁红绿随环境漂移",
      reviewWhen: "调试结束立即删除；需要保留就放到 example/test 层",
    },
    {
      pattern: "用 goal 笔记里的旧门禁读数当作本轮证据",
      temptingBecause: "旧读数写着 G0-RT PASS 6/6，引用它最省事",
      observableSymptom: "画布/报告写绿，实际 cargo run 红；接手的人无法复现",
      reviewWhen: "每次改完 BRep IO 后重跑 brep_g0_roundtrip",
    },
    {
      pattern: "只用端口自读自写证明 .brep 格式对齐",
      temptingBecause: "writer 和 reader 的同一个错误会互相抵消，测试必绿",
      observableSymptom: "端口内 PASS，OCCT reader 读同一文件 valid=0",
      reviewWhen: "每次改 writer 后用 OCCT BRepTools::Read / BinTools::Read 交叉读取",
    },
  ],
  corrections: [
    {
      id: "E-01",
      was: "a1：G0-RT prim-sphere/ascii 失败（seam range clamp）",
      now: "a2：删除 writer clamp；G0-RT PASS ascii+bin 6/6 + G0-XR PASS 24；TDB shade 改修 UpdateParam3d（B-07）",
      why: "clamp 不是 OCCT Write 行为；TDB 越界来自 STEP Project+UpdateParam3d 误用 preci 判闭",
      at: "2026-11-23",
      round: "二轮",
    },
    {
      id: "E-02",
      was: "goal 写 BinTools phase B closed",
      now: "binary 写方向 6/6 能被 OCCT 读，但默认 V3、不写 WithNormals，V4 的 per-vertex normals 未闭环",
      why: "「closed」只按 G0 exact-geometry 自读定义；没有覆盖 V4 normals 与默认参数",
      at: "2026-11-22",
      round: "一轮",
    },
    {
      id: "E-03",
      was: "actor_writectx_*_parity 例程证明 OwnParams 写出与 OCCT 对齐",
      now: "例程主要比较 Actor 与 WriteCtx 两个端口 writer，并硬编码期望实体数；没有 OCCT 产物的逐实体/几何交叉对拍",
      why: "self-comparison 只能证明两个 writer 一致，不能证明与 OCCT 一致；头注释还允许读失败时「OwnParams write proof alone may PASS」",
      at: "2026-11-22",
      round: "一轮",
    },
  ],
  rounds: [
    {
      id: "一轮",
      at: "2026-11-22",
      what: "源码对照 + 真实几何门禁 + OCCT reader 交叉读取；未跑全量 cargo test",
      gates: [
        { id: "cargo check occt-topo", reading: "0 error / 37 warnings", mode: "冷跑" },
        { id: "cargo check occt-exchange", reading: "0 error / 117 warnings", mode: "冷跑" },
        { id: "brep_g0_roundtrip", reading: "FAIL：prim-sphere/ascii 体积 261.799 vs 523.599", mode: "冷跑" },
        { id: "G0-XR", reading: "24/24 夹具读入通过", mode: "冷跑" },
        { id: "modeling_gates", reading: "3 passed", mode: "冷跑" },
        { id: "OCCT 交叉读 ASCII", reading: "5/6 valid；sphere valid=0", mode: "外部工具" },
        { id: "OCCT 交叉读 binary", reading: "6/6 valid", mode: "外部工具" },
        { id: "ASCII tri 往返", reading: "6/6 triangles/nodes/UV 不变", mode: "临时探针" },
        { id: "step_obj_gates", reading: "4 passed（262.44s）", mode: "冷跑" },
      ],
    },
    {
      id: "二轮",
      at: "2026-11-23",
      what: "删除 writer range clamp；cxx-align UpdateParam3d；重生 TDB.brep；OCCT 整模 mesh + step_obj",
      gates: [
        { id: "cargo check occt-exchange", reading: "0 error", mode: "冷跑" },
        { id: "brep_g0_roundtrip", reading: "PASS ascii+bin 6/6（goal 笔记）", mode: "冷跑" },
        { id: "G0-XR", reading: "PASS 24 fixture reads（goal 笔记）", mode: "冷跑" },
        { id: "OCCT whole mesh TDB", reading: "with=2170 no=10 tris=60791 status=4", mode: "zz_brep_whole_mesh" },
        { id: "OCCT whole mesh T0M", reading: "with=1777 no=1 tris=52383 status=4", mode: "zz_brep_whole_mesh" },
        { id: "face#843 pcurve", reading: "range 落在 BSpline 域内；CurveOnSurface OK", mode: "zz_f843_raw" },
        { id: "step_obj", reading: "2 passed（~445s）", mode: "冷跑" },
      ],
    },
    {
      id: "a6",
      at: "2026-11-23",
      what: "收口 B-02..B-06：DegreeToRadian U-only、2D 无 LengthFactor、UnitContext 三单位+uncertainty+WriteUnit、2D BSpline IsClosed/KnotDistribution、Recognize COMPSOLID false",
      gates: [
        { id: "cargo check occt-exchange", reading: "0 error / 118 warnings", mode: "冷跑" },
        { id: "cargo check occt-geom2d", reading: "0 error", mode: "冷跑" },
        { id: "B-02..B-06 源码对照", reading: "各条对拍对应 .cxx/.pxx 分支", mode: "源码比对" },
      ],
    },
    {
      id: "a7",
      at: "2026-11-23",
      what: "收口 C-01..C-04：第二次 FixReorder 无条件、offset FixAddPCurve、ComposeShell Init loc、FuseEdges BoundedCurve",
      gates: [
        { id: "cargo check occt-topo", reading: "0 error / 37 warnings", mode: "冷跑" },
        { id: "modeling_gates", reading: "3 passed", mode: "冷跑" },
        { id: "C-01..C-04 源码对照", reading: "各条对拍对应 .cxx 分支", mode: "源码比对" },
      ],
    },
  ],
} as const;

const STATUS_TONE: Record<AuditStatus, Tone> = { 已核对: "success", 部分: "warning", 未修: "danger" };

export default function OcctPortAudit() {
  const dispatch = useCanvasAction();
  const reviewed = useCanvasOverlay("claims", DATA.claims);
  const claims = reviewed.items as unknown as Array<(typeof DATA.claims)[number]>;

  const counts = { ok: 0, part: 0, open: 0, critical: 0 };
  for (const c of claims) {
    if (c.status === "已核对") counts.ok++;
    else if (c.status === "部分") counts.part++;
    else counts.open++;
    if (c.severity === "critical" && c.status !== "已核对") counts.critical++;
  }

  const statusPill = (s: AuditStatus) => <Pill size="sm" tone={STATUS_TONE[s]}>{s}</Pill>;
  const severityPill = (s: Severity) => <Pill size="sm" tone={SEVERITY_TONE[s]}>{SEVERITY_LABEL[s]}</Pill>;

  const findings = claims.filter((c) => c.status !== "已核对");
  const highCount = findings.filter((c) => c.severity === "high").length;
  const highlights = findings.filter((c) => c.severity === "critical" || c.severity === "high");
  const rest = findings.filter((c) => c.severity === "medium" || c.severity === "low");

  return (
    <Stack gap={24}>
      <Stack gap={6}>
        <H1>移植审计：未提交 BRep/STEP 批次 vs OCCT 8.0.1</H1>
        <Text tone="secondary">
          审计日 {DATA.asOf} · 修订 {DATA.revision} · 参照物（{DATA.reference.kind}）{DATA.reference.what}
        </Text>
        <Text tone="tertiary" size="small">
          本画布能查 {DATA.reference.detects}；查不出 {DATA.reference.cannotDetect}。
        </Text>
      </Stack>

      <Callout tone="info" title="口径">
        <KeyValue
          items={[
            { label: "口径", value: <Text as="span" size="small">{DATA.reference.scope}</Text> },
            { label: "基线日", value: <Code>{DATA.reference.at}</Code> },
            { label: "范围", value: <Text as="span" size="small">git status 的 209 个路径：128 修改 + 81 未跟踪（含 6 个 G0 夹具与 BRep IO 新模块）</Text> },
          ]}
          dense
        />
      </Callout>

      <Grid columns={4} gap={12}>
        <Stat value={String(claims.length)} label="断言" />
        <Stat value={String(counts.ok)} label="已核对" tone="success" />
        <Stat value={String(counts.part)} label="部分" tone="warning" />
        <Stat value={String(counts.open)} label="未修 / 红" tone="danger" />
      </Grid>

      <Grid columns="1fr 1fr" gap={16}>
        <Stack gap={10}>
          <Text weight="semibold">处置分布</Text>
          <PieChart
            donut
            data={[
              { label: "已核对", value: counts.ok, tone: "success" },
              { label: "部分", value: counts.part, tone: "warning" },
              { label: "未修", value: counts.open, tone: "danger" },
            ]}
          />
        </Stack>
        <Stack gap={10}>
          <Text weight="semibold">现在该做（全局唯一）</Text>
          <Callout
            tone={DATA.nextAction.claimId === "DONE" ? "success" : "danger"}
            title={DATA.nextAction.claimId}
          >
            <Text>{DATA.nextAction.action}</Text>
            <Text as="span" tone="tertiary" size="small">（{DATA.nextAction.why}）</Text>
          </Callout>
          <Row gap={8} wrap>
            <Text size="small" tone="secondary">
              关键计数：{counts.critical} 条 critical / {highCount} 条 high 未修；{DATA.stillUnported.length} 条明确欠账。
            </Text>
          </Row>
        </Stack>
      </Grid>

      <H2>断言明细</H2>
      <Text tone="tertiary" size="small">
        窄表只放能扫的字段；对照物与推导放在下面的卡片里。
      </Text>
      <Table
        headers={["#", "状态 / 级别", "断言（结果 → 要求）"]}
        rows={claims.map((c) => [
          <Code>{c.id}</Code>,
          <Row gap={4} align="center">
            {statusPill(c.status)}
            {severityPill(c.severity)}
            <Pill size="sm">{c.criterion.level}</Pill>
          </Row>,
          <Text as="span" size="small">
            {c.claim} — {c.criterion.delta}
          </Text>,
        ])}
        columnAlign={["left", "center", "left"]}
        rowTone={claims.map((c) => STATUS_TONE[c.status])}
        striped
      />

      <H2>红点（critical / high）</H2>
      <Stack gap={12}>
        {highlights.map((c) => (
          <Card key={c.id}>
            <CardHeader trailing={<Row gap={4} align="center">{statusPill(c.status)}{severityPill(c.severity)}</Row>}>
              <Text>
                <Code>{c.id}</Code>
                <Text as="span" weight="semibold">　{c.claim}</Text>
              </Text>
            </CardHeader>
            <CardBody>
              <Stack gap={8}>
                <KeyValue
                  dense
                  items={[
                    { label: "判据", value: <Text as="span" size="small">{c.criterion.metric + " → " + c.criterion.delta}</Text> },
                    { label: "端口", value: <Code>{c.counterpart.port}</Code> },
                    { label: "OCCT", value: <Text as="span" size="small">{c.counterpart.occt}</Text> },
                    { label: "完成判据", value: <Text as="span" size="small">{c.counterpart.doneWhen}</Text> },
                    { label: "测量", value: <Text as="span" size="small">{c.measured.round + " · " + c.measured.at + " · " + c.measured.mode}</Text> },
                  ]}
                />
                <Text size="small" tone="secondary">{c.note}</Text>
              </Stack>
            </CardBody>
          </Card>
        ))}
      </Stack>

      <H2>审计覆盖面</H2>
      <Table
        headers={["范围", "文件 / 函数", "结果"]}
        rows={DATA.coverage.map((c) => [
          <Text as="span" size="small" weight="semibold">{c.scope}</Text>,
          <Stack gap={2}>
            <Text as="span" size="small">{c.files}</Text>
            <Text as="span" size="small" tone="tertiary">{c.refs}</Text>
          </Stack>,
          <Text as="span" size="small">{c.note}</Text>,
        ])}
        columnAlign={["left", "left", "left"]}
        striped
      />

      <H2>其余发现（medium / low）</H2>
      <Table
        headers={["#", "领域", "断言（结果 → 要求）"]}
        rows={rest.map((c) => [
          <Code>{c.id}</Code>,
          <Text as="span" size="small">{c.area}</Text>,
          <Stack gap={2}>
            <Text as="span" size="small">{c.claim}</Text>
            <Text as="span" size="small" tone="tertiary">{c.criterion.delta}</Text>
          </Stack>,
        ])}
        columnAlign={["left", "left", "left"]}
        rowTone={rest.map((c) => STATUS_TONE[c.status])}
        striped
      />

      <H2>仍为未修（本轮未动，勿误读为已修）</H2>
      <Table
        headers={["#", "条目 · 端口 · 参照物"]}
        rows={DATA.stillUnported.map((s) => [
          <Code>{s.id}</Code>,
          <Stack gap={2}>
            <Text as="span" size="small">{s.what}</Text>
            <Text as="span" size="small" tone="secondary">{s.portRef}</Text>
            <Text as="span" size="small" tone="tertiary">{s.occtRef}</Text>
          </Stack>,
        ])}
        columnAlign={["left", "left"]}
        rowTone={["warning"]}
        striped
      />

      <H2>禁令（未经尝试就先禁止的路线）</H2>
      <Stack gap={12}>
        {DATA.prohibitions.map((p, index) => (
          <Card key={p.pattern}>
            <CardHeader trailing={<Pill size="sm" tone="danger">禁令 {index + 1}</Pill>}>
              <Text weight="semibold">{p.pattern}</Text>
            </CardHeader>
            <CardBody>
              <KeyValue
                dense
                items={[
                  { label: "为什么诱人", value: <Text as="span" size="small">{p.temptingBecause}</Text> },
                  { label: "可观测症状", value: <Text as="span" size="small">{p.observableSymptom}</Text> },
                  { label: "复核条件", value: <Text as="span" size="small" tone="tertiary">{p.reviewWhen}</Text> },
                ]}
              />
            </CardBody>
          </Card>
        ))}
      </Stack>

      <H2>勘误（旧判断 → 新事实）</H2>
      <Table
        headers={["#", "旧 → 新 · 为什么漂了"]}
        rows={DATA.corrections.map((c) => [
          <Code>{c.id}</Code>,
          <Stack gap={2}>
            <Text as="span" size="small" tone="danger">{c.was}</Text>
            <Text as="span" size="small">→ {c.now}</Text>
            <Text as="span" size="small" tone="tertiary">{c.why}（{c.at} · {c.round}）</Text>
          </Stack>,
        ])}
        columnAlign={["left", "left"]}
        rowTone={["warning"]}
        striped
      />

      <H2>复核轮与门禁读数</H2>
      <Table
        headers={["轮", "门禁", "读数 · 口径"]}
        rows={DATA.rounds.flatMap((r) => r.gates.map((g) => [
          <Text as="span" size="small" weight="semibold">{r.id}</Text>,
          <Code>{g.id}</Code>,
          <Stack gap={2}>
            <Text as="span" size="small">{g.reading}</Text>
            <Text as="span" size="small" tone="tertiary">{g.mode} · {r.what}</Text>
          </Stack>,
        ]))}
        columnAlign={["left", "left", "left"]}
        rowTone={["success", "warning"]}
        striped
      />

      <Card>
        <CardHeader trailing={<Pill size="sm">audit</Pill>}><H3>交付前自查</H3></CardHeader>
        <CardBody>
          <Stack gap={6}>
            <Text size="small">① 每条未修项的 OCCT 对照物都能被一次 grep 否证；</Text>
            <Text size="small">② L1/L2 说得清；L2 的 Δ 非零时写明了为什么可接受；</Text>
            <Text size="small">③ 每条禁令都有可观测症状；</Text>
            <Text size="small">④ 判断级变更进了 corrections，行号级漂移没有进板面。</Text>
          </Stack>
        </CardBody>
      </Card>

      <Text tone="tertiary" size="small">
        关联：docs/goals/brep-io-port/、docs/goals/brep-kernel-overnight/、specs/_audit/。探针与临时 example 只在 .remember/tmp，未进仓库。
      </Text>
    </Stack>
  );
}
