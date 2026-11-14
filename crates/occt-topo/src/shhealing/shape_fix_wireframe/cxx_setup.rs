use super::ShapeFixWireframe;

impl ShapeFixWireframe {
    pub fn cxx_shape_fix_wireframe(&mut self) {
        // 
        // ShapeFix_Wireframe::ShapeFix_Wireframe()
        // {
        //   ClearStatuses();
        //   myModeDrop   = false;
        //   myLimitAngle = -1;
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::ClearStatuses` — cxx control-flow cite block.
    pub fn cxx_clear_statuses(&mut self) {
        // 
        // void ShapeFix_Wireframe::ClearStatuses()
        // {
        //   int emptyStatus = ShapeExtend::EncodeStatus(ShapeExtend_OK);
        // 
        //   myStatusWireGaps   = emptyStatus;
        //   myStatusSmallEdges = emptyStatus;
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::Load` — cxx control-flow cite block.
    pub fn cxx_load(&mut self) {
        // 
        // void ShapeFix_Wireframe::Load(const TopoDS_Shape& shape)
        // {
        //   ClearStatuses();
        //   myShape = shape;
        // }
        let _ = self;
    }
}
