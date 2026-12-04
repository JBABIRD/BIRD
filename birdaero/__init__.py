# SPDX-License-Identifier: MIT
# BIRDaero for Blender - virtual wind tunnel (formerly "BIRDaero").
#   * Main engine: FluidX3D (GPU lattice Boltzmann, https://github.com/ProjectPhysX/FluidX3D, (c) Dr. Moritz Lehmann).
#     FluidX3D is not bundled: the add-on downloads and builds it on the user's machine, under its own license
#     (non-commercial use only).
#   * Accurate engine: OpenFOAM v2606 (openfoam.com, GPL) installed by the user in WSL2; the add-on writes and runs a
#     snappyHexMesh + simpleFoam (k-omega SST) case and reads the results back.
#   * Quick preview engine: CPU (NumPy) port of the Slipstream browser wind tunnel
#     (https://github.com/cekuhnen/Slipstream, (c) 2026 Claas Kuhnen, MIT License).

bl_info = {
    "name": "BIRDaero",
    "author": "JBABIRD; CPU engine ported from Claas Kuhnen's Slipstream; GPU engine FluidX3D by Moritz Lehmann",
    "version": (0, 2, 0),
    "blender": (4, 2, 0),
    "location": "3D Viewport > Sidebar (N) > BIRDaero",
    "description": "Virtual wind tunnel (FluidX3D on the GPU, or a quick CPU preview): streamlines, surface pressure, "
                   "flow slices and drag/lift",
    "category": "Physics",
}

try:
    import bpy
except ImportError:  # allows the solver modules to be imported and tested outside Blender
    bpy = None

if bpy is not None:
    import math
    import threading
    import time
    import numpy as np
    from mathutils import Matrix, Vector
    from bpy.props import (BoolProperty, EnumProperty, FloatProperty, IntProperty, PointerProperty, StringProperty)

    import json
    import re
    import os
    import subprocess
    from . import lbm, voxel, fields, fx_backend, of_backend, aero, modelcheck, ride

    COLL_NAME = "BIRDaero"
    OUTPUT_NAMES = ("BIRDaero Tunnel", "BIRDaero Streamlines", "BIRDaero Slice", "BIRDaero Wheels")

    # short explanations shown under "What do these numbers mean?" in the Results panel
    RESULT_HELP_FX = (
        ("Calibrated Cd",
         "The number to compare with published drag coefficients (e.g. Taycan 0.22). It is the raw Cd scaled "
         "by a reference CFD test (DrivAerML) at the same grid. Lower = less air resistance. Checked on 22 real "
         "cars: about ±5% on average, up to ±10%. Imported models have a closed front and a smooth floor, so for a "
         "combustion car (Electric car unticked) the Combustion type's amount (+0.02 / +0.05 / +0.08) is added for "
         "the radiator airflow and the rough real underbody. Differences between close variants (under ~5%) are "
         "below what BIRDaero can resolve."),
        ("Calibrated drag · kW",
         "Air-resistance force on the model at the set air speed (in newtons), and the power needed only to "
         "push through the air at that speed. Both grow fast with speed (force with speed², power with speed³)."),
        ("Drag coeff. Cd (raw)",
         "Cd straight from the solver, about 2× too high without a wall model; use it only to compare runs "
         "at the same settings. '±' is how much it still wandered while averaging."),
        ("Lift / Downforce coeff. Cl",
         "Vertical force coefficient. Positive lifts the model (less grip), negative presses it down. "
         "Not calibrated: use it to compare variants."),
        ("Side coeff. Cs",
         "Sideways force coefficient. Near 0 for a symmetric model in straight flow; grows with yaw (crosswind)."),
        ("Frontal area",
         "Size of the model's shadow seen from the front, mirrors and wheels included. All coefficients use "
         "it, so a model with extra width (e.g. large mirrors) reads a lower Cd. Cd × area sets the drag force."),
        ("Drag force · Drag power · Lift force",
         "The same forces from the raw (uncalibrated) coefficients."),
        ("Reynolds",
         "Ratio of the air's momentum to its viscosity at real size and speed, and the value simulated. "
         "When they match, the flow behaves like the real car's."),
        ("Blockage",
         "Share of the tunnel cross-section the model fills. Under 10% the tunnel walls barely affect the result."),
        ("Settled",
         "How much Cd still changed at the end of the run. Under 2% means the result has settled."),
    )
    RESULT_HELP_OF = (
        ("Drag coeff. Cd",
         "Air-resistance coefficient from OpenFOAM, on the model's own frontal area. No calibration: steady RANS "
         "(k-omega SST) with wall functions at full scale, averaged over the last 30% of iterations. Lower = less "
         "drag. How close it gets to a published value depends mostly on how much detail the model has."),
        ("Lift / Downforce coeff. Cl",
         "Vertical force coefficient. Positive lifts the model, negative presses it down."),
        ("Side coeff. Cs",
         "Sideways force coefficient; near 0 in straight flow, grows with yaw."),
        ("Frontal area",
         "The model's shadow seen from the front, mirrors and wheels included. Cd x area sets the drag force."),
        ("Drag force · Drag power · Lift force",
         "Forces at the set air speed, and the power needed only to push through the air."),
        ("Wheels",
         "With the moving road, the tyres are found where the model touches the ground and turn at road speed "
         "(rotating wall), like on a rolling-road wind tunnel. The wire circles show what was found."),
        ("Settled",
         "How much Cd changed between the two halves of the averaging window. Under 2% is settled; more means "
         "the flow is unsteady or needs more iterations (use a finer quality)."),
    )
    RESULT_HELP_CPU = (
        ("Drag coeff. Cd",
         "Air-resistance coefficient. Lower = less drag. The CPU preview runs at a scaled-down Reynolds number, "
         "so treat it as rough; use FluidX3D for real numbers."),
        ("Lift / Downforce coeff. Cl",
         "Vertical force coefficient. Positive lifts the model, negative presses it down."),
        ("Side coeff. Cs",
         "Sideways force coefficient; near 0 in straight flow, grows with yaw."),
        ("Frontal area",
         "The model's shadow seen from the front; all coefficients use it."),
        ("Drag force · Drag power · Lift force",
         "Forces at the set air speed, and the power needed only to push through the air."),
        ("Reynolds",
         "Real value vs the value simulated. The preview's is much lower, which is why its numbers are rough."),
        ("Blockage",
         "Share of the tunnel cross-section the model fills. Keep it under 10%."),
        ("Settled",
         "How much Cd still changed at the end of the run. Under 2% means the result has settled."),
    )

    def _case_key(scene):
        """Name of the model being tested (its collection), used to keep each model's outputs apart."""
        for src in ((RUN.get('meta') if RUN else None), (LAST.get('meta') if LAST else None)):
            if src and src.get('case'):
                return src['case']
        return scene.name

    def _oname(scene, base):
        """Per-model output names, so runs on different models don't replace each other's objects."""
        return "%s (%s)" % (base, _case_key(scene))

    GENERIC_COLL = re.compile(r'^(Sketchfab_model|Sketchfab_Scene|RootNode|Root|Collection|Scene|Armature|Object)'
                              r'([ ._]\d+)?$', re.I)

    def _case_name(objs, scene):
        """The model's name: the smallest collection holding all its objects (directly or in sub-collections, e.g. a
        car split into "body" and "wheels"), skipping generic import names such as "Sketchfab_model.015"."""
        parent = {}
        for c in bpy.data.collections:
            for ch in c.children:
                parent.setdefault(ch.name, c.name)
        names = None
        for o in objs:
            cs = set()
            for c in _collections_of(o):
                n, k = c.name, 0
                while n and k < 32:
                    cs.add(n)
                    n, k = parent.get(n), k + 1
            names = cs if names is None else (names & cs)
        if names:
            name = min(names, key=lambda n: (len(bpy.data.collections[n].all_objects), n))
            for _ in range(4):
                if not GENERIC_COLL.match(name) or name not in parent:
                    break
                name = parent[name]
            return name
        root = objs[0] if objs else None
        while root is not None and root.parent is not None:
            root = root.parent
        return root.name if root is not None else scene.name
    RUN = {}      # live run state (thread, tunnel, judge, info)
    LAST = {}     # last finished result, for rebuilding visuals

    # ------------------------------------------------------------------ properties
    RES_ITEMS = [
        ('DRAFT', "Draft", "80 x 40 x 40 cells - seconds to a minute"),
        ('LOW', "Low", "96 x 48 x 48 cells - about a minute"),
        ('MEDIUM', "Medium", "128 x 64 x 64 cells - a few minutes"),
        ('HIGH', "High", "176 x 88 x 88 cells - 10+ minutes"),
        ('ULTRA', "Ultra", "240 x 120 x 120 cells - very slow on CPU"),
    ]
    AXIS_ITEMS = [
        ('NEG_Y', "-Y", "Model nose points along -Y (Blender's front view convention)"),
        ('POS_Y', "+Y", "Model nose points along +Y"),
        ('NEG_X', "-X", "Model nose points along -X"),
        ('POS_X', "+X", "Model nose points along +X"),
    ]
    AXIS_VEC = {'NEG_Y': (0, -1, 0), 'POS_Y': (0, 1, 0), 'NEG_X': (-1, 0, 0), 'POS_X': (1, 0, 0)}

    def _detect_vram_mb():
        d = fx_backend.detect_memory()
        return int(d['memory_mb']) if d else 0

    class BirdaeroPreferences(bpy.types.AddonPreferences):
        bl_idname = __package__

        fx_dir: StringProperty(name="FluidX3D Folder", subtype='DIR_PATH', default=fx_backend.default_install_dir(),
                               description="Private FluidX3D checkout used by the add-on (downloaded on first run). "
                                           "Its setup.cpp and defines.hpp get replaced, so don't point this at a "
                                           "copy you use for other things")
        vram_mb: IntProperty(name="GPU Memory to Use (MB)", default=0, min=0,
                             description="Memory budget for the simulation grid; 0 = automatic: about 70% of a "
                                         "graphics card's memory, 60% of the GPU share of a Mac's unified memory")
        precision: EnumProperty(name="Storage", items=[
            ('FP16S', "FP16S (fast)", "16-bit storage: half the memory, twice the speed (FluidX3D default)"),
            ('FP16C', "FP16C (accurate)", "16-bit storage with a more accurate custom format, a bit slower"),
            ('FP32', "FP32", "32-bit storage: twice the memory")], default='FP16S')

        def draw(self, context):
            L = self.layout
            L.prop(self, "fx_dir")
            row = L.row()
            row.prop(self, "vram_mb")
            d = fx_backend.detect_memory()
            budget, buf = fx_backend.memory_budget(d, self.vram_mb)
            col = L.column(align=True)
            col.scale_y = 0.8
            if d:
                col.label(text="%s: %d MB %s (%s)" % (d.get('name', 'GPU'), d['memory_mb'],
                                                      "unified memory" if d.get('unified') else "VRAM",
                                                      d.get('source', '')), icon='INFO')
                col.label(text="Grid budget %d MB%s" % (budget, (", largest single buffer %d MB" % buf) if buf else ""),
                          icon='BLANK1')
            else:
                col.label(text="GPU memory unknown until the first run: using %d MB" % budget, icon='INFO')
            col.operator("birdaero.forget_device", icon='FILE_REFRESH')
            L.prop(self, "precision")
            box = L.box()
            for line in ("FluidX3D (c) Dr. Moritz Lehmann - github.com/ProjectPhysX/FluidX3D.",
                         "It is downloaded and compiled on this computer and used under its own license:",
                         "free for public research, education and personal use; no commercial or military use."):
                box.label(text=line)

    def _prefs():
        try:
            return bpy.context.preferences.addons[__package__].preferences
        except (KeyError, AttributeError):
            return None

    def _vram_budget():
        """(grid budget MB, largest single buffer MB or None)."""
        p = _prefs()
        return fx_backend.memory_budget(None, p.vram_mb if p else 0)

    class BIRDAERO_OT_forget_device(bpy.types.Operator):
        bl_idname = "birdaero.forget_device"
        bl_label = "Measure GPU Again"
        bl_description = ("Forget the GPU limits FluidX3D reported (or that were learned from an out-of-memory "
                          "error); the next run measures them again")

        def execute(self, context):
            try:
                os.remove(fx_backend.device_info_path())
            except OSError:
                pass
            return {'FINISHED'}

    class BirdaeroSettings(bpy.types.PropertyGroup):
        engine: EnumProperty(name="Engine", items=[
            ('FLUIDX3D', "FluidX3D (GPU)", "Real-Reynolds-number LES on the GPU with FluidX3D: millions of cells, "
                                           "numbers worth comparing"),
            ('OPENFOAM', "OpenFOAM (accurate, CPU)", "OpenFOAM v2606 in WSL2: meshes the model with snappyHexMesh and "
                                                    "solves steady RANS (k-omega SST): absolute drag without "
                                                    "calibration, minutes to hours"),
            ('CPU', "Quick Preview (CPU)", "Slipstream's small CPU tunnel: flow pictures in seconds, rough numbers")],
            default='FLUIDX3D')
        quality: EnumProperty(name="Quality", items=[
            ('PREVIEW', "Preview", "90 cells along the model, short run: pictures in about a minute"),
            ('STANDARD', "Standard", "145 cells along the model, 4 + 4 model lengths of air"),
            ('FINE', "Fine", "180 cells along the model, longer averaging"),
            ('MAX', "Max (all GPU memory)", "As many cells as the GPU budget allows: most detail, slowest; "
                                           "calibration is only measured up to Fine"),
            ('ZOOM', "Fine Zoom (experimental)", "A Standard run of the whole tunnel, then a box around the model with "
                                                 "~360 cells along it, fed by the coarse run's flow: 2x finer than "
                                                 "Fine for about 1.4x the time")], default='STANDARD')
        tunnel: EnumProperty(name="Tunnel Size", items=[
            ('COMPACT', "Compact", "Smaller box, more cells on the model, more wall effect"),
            ('STANDARD', "Standard", "About 3% blockage for a car"),
            ('LARGE', "Large", "Least wall effect, fewer cells on the model")], default='STANDARD')
        ground: EnumProperty(name="Ground", items=[
            ('MOVING', "Moving Road", "Floor moves at the wind speed like a road, except right at the tyre contact patches "
                                      "(rigid models can't roll their wheels)"),
            ('FIXED', "Fixed Floor", "Floor stands still, like a simple wind tunnel"),
            ('NONE', "No Floor", "Model floats in free air (aircraft, helmets, drones)")], default='MOVING')
        gap: FloatProperty(name="Ride Gap", default=0.0, min=0.0, unit='LENGTH',
                           description="Extra gap between the model's lowest point and the floor (real-world size)")
        calibration: EnumProperty(name="Calibration", items=[
            ('CAR', "Car (DrivAer)", "Scale drag by the DrivAerML car test: for cars and similar road vehicles"),
            ('BLUFF', "Bluff Body (Ahmed)", "Scale drag by the Ahmed body test: for simple blunt shapes"),
            ('NONE', "None", "Show only the raw FluidX3D drag")], default='CAR')
        electric_car: BoolProperty(
            name="Electric car", default=False, update=lambda self, ctx: _redraw_views(),
            description="Tick for an electric car: little cooling airflow and a flat battery floor, so nothing is "
                        "added. Unticked (combustion engine), the Combustion type's amount is added to the calibrated "
                        "Cd for the radiator airflow and the rough real underbody (exhaust, suspension, tank) that "
                        "imported models leave out")
        combustion_type: EnumProperty(
            name="Combustion", default='STANDARD', update=lambda self, ctx: _redraw_views(),
            description="What the real combustion car has that the imported model leaves out (measured on ten cars)",
            items=[('EFFICIENT', "Efficient (+0.02)",
                    "Radiator shutters and a covered underbody, often hybrids: Octavia, Octavia Combi, Kodiaq, "
                    "Tiguan, Lexus ES 300h needed +0.023 ± 0.009"),
                   ('STANDARD', "Standard (+0.05)",
                    "Ordinary open grille and partly covered underbody: Formentor, K4 needed +0.06; the average of "
                    "all ten combustion cars is +0.05"),
                   ('SPORT', "Sport / off-road (+0.08)",
                    "Large cooling intakes, performance or off-road underbody: BMW M4, Range Rover Velar and L405 "
                    "needed +0.084 ± 0.018")])
        resolution: EnumProperty(name="Resolution", items=RES_ITEMS, default='LOW')
        forward_axis: EnumProperty(name="Nose Direction", items=AXIS_ITEMS, default='NEG_Y',
                                   description="Which way the front of the model faces; the air blows at it")
        speed: FloatProperty(name="Air Speed", default=140.0, min=1.0, max=1200.0, soft_max=400.0,
                             description="Air speed in km/h (the CPU preview caps it at 200)")
        real_length: FloatProperty(name="Real Length", default=0.0, min=0.0, unit='LENGTH', precision=3,
                                   update=lambda self, ctx: _real_length_edited(self, ctx),
                                   description="Real-world length of the model along the flow. Filled in automatically "
                                               "with the measured length when you select a model; type the real length "
                                               "if the model is not to scale (remembered per model)")
        length_case: StringProperty(options={'HIDDEN'})       # model whose length is in Real Length
        length_overrides: StringProperty(options={'HIDDEN'})  # JSON: model name -> length typed by the user
        size: FloatProperty(name="Scale in Tunnel", default=0.35, min=0.08, max=0.6, subtype='FACTOR',
                            description="Model length as a fraction of the tunnel length (smaller = less wall effect, fewer cells on the model)")
        height: FloatProperty(name="Height", default=0.0, min=0.0, max=0.6, subtype='FACTOR',
                              description="Gap under the model as a fraction of the tunnel height")
        yaw: FloatProperty(name="Yaw", default=0.0, min=-45.0, max=45.0, description="Crosswind angle (degrees)")
        pitch: FloatProperty(name="Pitch", default=0.0, min=-30.0, max=30.0, description="Nose up/down angle (degrees)")
        keep_thin: BoolProperty(name="Keep Thin Parts", default=True,
                                description="Mark every cell the surface touches, so thin or open parts (wings, mirrors, sheets) stay solid")
        precise: BoolProperty(name="Precise Average", default=False,
                              description="Keep averaging 2-4 passes of air after the flow is steady, for a tighter ± on the numbers")

        make_lines: BoolProperty(name="Streamlines", default=True)
        lines_y: IntProperty(name="Rows", default=10, min=1, max=60)
        lines_z: IntProperty(name="Columns", default=14, min=1, max=60)
        line_radius: FloatProperty(name="Tube Radius", default=0.12, min=0.0, max=2.0,
                                   description="Streamline tube radius in grid cells (0 = edges only)")
        make_pressure: BoolProperty(name="Surface Pressure", default=True)
        pressure_material: BoolProperty(
            name="Pressure Material", default=True,
            description="After a run, show the pressure colours on the model as a material (Material Preview and "
                        "renders). Your own materials are kept and come back with 'Original Materials'")
        cp_min: FloatProperty(name="Cp min", default=-1.5, soft_min=-3.0, soft_max=0.0, precision=2,
                              description="Pressure coefficient shown as deep blue (suction)",
                              update=lambda self, ctx: _update_cp_range(self))
        cp_max: FloatProperty(name="Cp max", default=1.0, soft_min=0.0, soft_max=1.5, precision=2,
                              description="Pressure coefficient shown as red (stagnation: Cp = 1 at the nose)",
                              update=lambda self, ctx: _update_cp_range(self))
        show_colorbar: BoolProperty(name="Color Bar", default=True,
                                    description="Show a colour bar with the Cp values in the 3D view while pressure colours are shown "
                                                "(Material Preview / Rendered with the pressure material, or Solid with attribute colours)",
                                    update=lambda self, ctx: _redraw_views())
        make_slice: BoolProperty(name="Slice Plane", default=True)
        slice_axis: EnumProperty(name="Slice", items=[('SIDE', "Side", "Vertical plane along the flow"),
                                                      ('TOP', "Top", "Horizontal plane")], default='SIDE')
        slice_pos: FloatProperty(name="Position", default=0.5, min=0.0, max=1.0, subtype='FACTOR')
        slice_mode: EnumProperty(name="Show", items=[('SPEED', "Speed", ""), ('PRESSURE', "Pressure", ""),
                                                     ('SWIRL', "Swirl", "Vorticity across the plane")], default='SPEED')
        show_tunnel: BoolProperty(name="Tunnel Box", default=True)
        of_quality: EnumProperty(name="Quality", items=[
            (k, v['label'], v['note']) for k, v in of_backend.QUALITY.items()], default='STANDARD')
        spin_wheels: BoolProperty(name="Spinning Wheels", default=True,
                                  description="Find the tyres where the model touches the ground and let them turn at "
                                              "road speed (moving road only)")
        of_skin: BoolProperty(name="Watertight Hull", default=True,
                              description="Simulate a sealed outer hull of the model (gaps of a few cm closed, interior "
                                          "parts dropped), like the FluidX3D voxel model. Turn off only for clean, "
                                          "closed CAD surfaces")
        of_cores: IntProperty(name="CPU Cores", default=0, min=0, max=256,
                              description="Cores OpenFOAM may use (0 = half of the logical processors)")
        of_env: StringProperty(default="")  # result of the last OpenFOAM check
        wheel_info: StringProperty(default="")
        show_help: BoolProperty(name="What do these numbers mean?", default=False,
                                description="Show a short explanation of every result value")

        # results (written by the add-on)
        status: StringProperty(default="")
        progress: FloatProperty(default=0.0, min=0.0, max=1.0, subtype='FACTOR')
        has_result: BoolProperty(default=False)
        cd: FloatProperty(default=0.0)
        cl: FloatProperty(default=0.0)
        cs: FloatProperty(default=0.0)
        se_cd: FloatProperty(default=0.0)
        se_cl: FloatProperty(default=0.0)
        area: FloatProperty(default=0.0)
        drag_n: FloatProperty(default=0.0)
        lift_n: FloatProperty(default=0.0)
        power_kw: FloatProperty(default=0.0)
        re_real: FloatProperty(default=0.0)
        re_sim: FloatProperty(default=0.0)
        blockage: FloatProperty(default=0.0)
        rate: FloatProperty(default=0.0)
        note: StringProperty(default="")
        eta: FloatProperty(default=-1.0)
        cal: FloatProperty(default=0.0)  # calibration factor used for the last FluidX3D run (0 = none)
        history: StringProperty(default="[]")  # JSON list of finished runs, for comparing models
        drift: FloatProperty(default=0.0)
        grid_info: StringProperty(default="")
        case_dir: StringProperty(default="")
        result_file: StringProperty(default="")
        cal_v: IntProperty(default=0)  # version of the stored calibration factor (0 = before v0.6.3, 3 = v0.6.3-v0.7.0, 4 = v0.7.1+)
        car_view: EnumProperty(name="On the car", default='PRESSURE', update=lambda self, ctx: _switch_car_view(self),
                               items=[('PRESSURE', "Pressure", "Surface pressure (Cp): red = high pressure, blue = suction"),
                                      ('DRAG', "Drag map", "Where the surface costs drag (red) or pulls the car forward "
                                                           "(blue): the force on every surface cell, smoothed")])
        show_curve: BoolProperty(name="Drag build-up", default=True, update=lambda self, ctx: _redraw_views(),
                                 description="Show the drag build-up curve from the nose to the tail in the viewport")
        show_spots: BoolProperty(name="Hot spots", default=True, update=lambda self, ctx: _redraw_views(),
                                 description="Mark the places that cost the most drag in the viewport")
        insight: StringProperty(options={'HIDDEN'})       # JSON: drag analysis of the last run (areas, curve, spots)
        check_before_run: BoolProperty(name="Check before run", default=True,
                                       description="Check the model for open doors, floating parts and wrong scale "
                                                   "before every run")
        check_result: StringProperty(options={'HIDDEN'})  # JSON: last model check
        shown_run: StringProperty(options={'HIDDEN'})     # id of the run shown in the Results Library
        cmp_a: PointerProperty(type=bpy.types.Collection, name="Baseline (A)",
                               description="Collection with the baseline design")
        cmp_b: PointerProperty(type=bpy.types.Collection, name="Variant (B)",
                               description="Collection with the variant to compare (same place in the scene)")
        compare: StringProperty(options={'HIDDEN'})       # JSON: last variant comparison
        cmp_state: StringProperty(default="")
        show_planes: BoolProperty(name="Planes", default=True,
                                  description="Show or hide all planes added by clicking on the model (viewport and render)",
                                  update=lambda self, ctx: _update_planes_visibility(self))

    # ------------------------------------------------------------------ geometry gathering
    def _rotation(st):
        f = np.array(AXIS_VEC[st.forward_axis], float)
        xt = -f
        yt = np.array([0.0, 0.0, 1.0])
        zt = np.cross(xt, yt)
        R = np.stack([xt, yt, zt])  # world -> tunnel axes
        a = math.radians(-st.yaw)
        Ry = np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])
        b = math.radians(-st.pitch)
        Rz = np.array([[math.cos(b), -math.sin(b), 0], [math.sin(b), math.cos(b), 0], [0, 0, 1]])
        return R, Ry @ Rz @ R

    DIM_CACHE = {}

    def _model_dims(context, st):
        """Length along the flow, overall width (mirrors included) and height of the selected model, in metres.
        The world-space box is cached until the selection, the objects' placement or their vertex counts change; the
        nose direction only swaps its axes, so changing it costs nothing."""
        objs = _targets(context)
        if not objs:
            return None
        unit = context.scene.unit_settings.scale_length or 1.0
        key = tuple((o.as_pointer(), len(o.data.vertices), tuple(round(v, 5) for row in o.matrix_world for v in row))
                    for o in sorted(objs, key=lambda o: o.name))
        if DIM_CACHE.get('key') != key:
            lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
            dg = context.evaluated_depsgraph_get() if any(o.modifiers for o in objs) else None
            for o in objs:
                me, ev = o.data, None
                if dg is not None and o.modifiers:
                    ev = o.evaluated_get(dg)
                    me = ev.to_mesh()
                try:
                    n = len(me.vertices)
                    if n == 0:
                        continue
                    co = np.empty(n * 3, dtype=np.float64)
                    me.vertices.foreach_get('co', co)
                finally:
                    if ev is not None:
                        ev.to_mesh_clear()
                mw = np.array(o.matrix_world)
                P = co.reshape(-1, 3) @ mw[:3, :3].T + mw[:3, 3]
                lo, hi = np.minimum(lo, P.min(0)), np.maximum(hi, P.max(0))
            DIM_CACHE['key'], DIM_CACHE['box'] = key, (lo, hi)
        lo, hi = DIM_CACHE['box']
        if not np.all(np.isfinite(lo)):
            return None
        R, _ = _rotation(st)  # the model's own axes: a signed permutation of the world axes
        ext = (np.abs(R) @ (hi - lo)) * unit
        return (float(ext[0]), float(ext[2]), float(ext[1]))  # length, width, height

    LEN_STATE = {'auto': False, 'pending': False}

    def _length_key(context, st):
        objs = _targets(context)
        return ("%s|%s" % (_case_name(objs, context.scene), st.forward_axis)) if objs else ""

    def _sync_length(context, st):
        """Put the selected model's length into Real Length: the length typed earlier for this model, otherwise the
        measured one. Runs when another model is selected and right before a run."""
        key = _length_key(context, st)
        if not key or key == st.length_case:
            return
        dims = _model_dims(context, st)
        if not dims:
            return
        unit = context.scene.unit_settings.scale_length or 1.0
        try:
            typed = json.loads(st.length_overrides or "{}")
        except ValueError:
            typed = {}
        value = typed.get(key.rsplit('|', 1)[0], dims[0] / unit)
        LEN_STATE['auto'] = True
        try:
            st.real_length = value
            st.length_case = key
        finally:
            LEN_STATE['auto'] = False

    def _sync_length_soon():
        if LEN_STATE['pending']:
            return

        def run():
            LEN_STATE['pending'] = False
            try:
                ctx = bpy.context
                if ctx.scene is not None and hasattr(ctx.scene, 'birdaero'):
                    _sync_length(ctx, ctx.scene.birdaero)
            except Exception:
                import traceback
                traceback.print_exc()
            return None
        LEN_STATE['pending'] = True
        bpy.app.timers.register(run, first_interval=0.05)

    def _real_length_edited(st, context):
        """Remember a length the user typed, per model; typing the measured length (or 0) forgets it."""
        if LEN_STATE['auto']:
            return
        key = _length_key(context, st) or st.length_case
        if not key:
            return
        name = key.rsplit('|', 1)[0]
        try:
            typed = json.loads(st.length_overrides or "{}")
        except ValueError:
            typed = {}
        dims = _model_dims(context, st)
        unit = context.scene.unit_settings.scale_length or 1.0
        measured = dims[0] / unit if dims else 0.0
        if st.real_length <= 0 or (measured and abs(st.real_length - measured) < 0.005 * measured):
            typed.pop(name, None)
        else:
            typed[name] = round(st.real_length, 4)
        LEN_STATE['auto'] = True
        try:
            st.length_overrides = json.dumps(typed)
            st.length_case = key
            if st.real_length <= 0 and measured:
                st.real_length = measured
        finally:
            LEN_STATE['auto'] = False

    def _object_triangles(obj, depsgraph):
        ev = obj.evaluated_get(depsgraph)
        me = ev.to_mesh()
        try:
            me.calc_loop_triangles()
            nv = len(me.vertices)
            nt = len(me.loop_triangles)
            if nt == 0:
                return np.zeros((0, 3, 3))
            co = np.empty(nv * 3, dtype=np.float64)
            me.vertices.foreach_get('co', co)
            tri = np.empty(nt * 3, dtype=np.int64)
            me.loop_triangles.foreach_get('vertices', tri)
            co = co.reshape(-1, 3)
            mw = np.array(obj.matrix_world)
            co = co @ mw[:3, :3].T + mw[:3, 3]
            return co[tri.reshape(-1, 3)]
        finally:
            ev.to_mesh_clear()

    OUTPUT_RX = re.compile(r'^(BIRDaero|Slipstream) (Tunnel|Streamlines|Slice|Wheels|Plane)\b')

    # Blender's Object.children and Object.users_collection scan every object / collection in the file on each
    # call (bpy_types.py). In a file with ~10,000 objects that made selecting a car, changing the nose direction and
    # Check Model take seconds. One pass over the file builds both maps instead (~20 ms); the maps live for a short
    # moment so a panel redraw reuses them, and every operator that re-parents objects drops them.
    _IDX = {'t': -1.0, 'children': None, 'colls': None}
    IDX_TTL = 0.5  # seconds

    def _index_reset():
        _IDX['children'] = None

    def _index():
        now = time.perf_counter()
        if _IDX['children'] is None or now - _IDX['t'] > IDX_TTL:
            children, colls = {}, {}
            for o in bpy.data.objects:
                p = o.parent
                if p is not None:
                    children.setdefault(p.as_pointer(), []).append(o)
            for c in bpy.data.collections:
                for o in c.objects:
                    colls.setdefault(o.as_pointer(), []).append(c)
            _IDX.update(t=now, children=children, colls=colls)
        return _IDX

    def _children(o):
        return _index()['children'].get(o.as_pointer(), ())

    def _collections_of(o):
        """Collections (not the scene's master collection) that hold the object directly."""
        return _index()['colls'].get(o.as_pointer(), ())

    def _is_output(o):
        """Objects the add-on created itself must never be simulated."""
        if o.name in OUTPUT_NAMES or OUTPUT_RX.match(o.name) or 'bird_plane' in o:
            return True
        return any(c.name == COLL_NAME or c.name.startswith(COLL_NAME + " (") for c in _collections_of(o))

    _TGT = {'key': None, 'out': None}

    def _targets(context):
        """Selected meshes plus every visible mesh below a selected object (e.g. the empty at the top of an
        imported Sketchfab/FBX hierarchy). Reused while the selection, active object and file index don't change."""
        try:
            selected = context.selected_objects
        except AttributeError:
            selected = []
        act = context.active_object
        idx = _index()
        key = (idx['t'], tuple(o.as_pointer() for o in selected), act.as_pointer() if act is not None else 0)
        if _TGT['key'] == key:
            try:
                return [o for o in _TGT['out'] if o.name]  # raises ReferenceError if one was deleted
            except ReferenceError:
                pass
        sel = [o for o in selected if not _is_output(o)]
        if not sel and act is not None and not _is_output(act):
            sel = [act]
        out, seen = [], set()
        stack = list(sel)
        while stack:
            o = stack.pop()
            ptr = o.as_pointer()
            if ptr in seen or _is_output(o):
                continue
            seen.add(ptr)
            try:
                visible = o.visible_get()
            except RuntimeError:
                visible = False
            if o.type == 'MESH' and visible:
                out.append(o)
            stack.extend(_children(o))
        _TGT['key'], _TGT['out'] = key, out
        return list(out)

    def _vertex_probes(objs):
        """World-space vertex positions and normals of the target meshes, plus per-object counts."""
        P, Nn, counts = [], [], []
        for obj in objs:
            me = obj.data
            nv = len(me.vertices)
            co = np.empty(nv * 3)
            me.vertices.foreach_get('co', co)
            nrm = np.empty(nv * 3)
            try:
                me.vertex_normals.foreach_get('vector', nrm)
            except AttributeError:
                me.vertices.foreach_get('normal', nrm)
            mw = np.array(obj.matrix_world)
            P.append(co.reshape(-1, 3) @ mw[:3, :3].T + mw[:3, 3])
            Nn.append(nrm.reshape(-1, 3) @ np.linalg.inv(mw[:3, :3]))  # inverse-transpose for normals
            counts.append((obj.name, nv))
        if not P:
            return np.zeros((0, 3)), np.zeros((0, 3)), counts
        return np.concatenate(P), np.concatenate(Nn), counts

    # ------------------------------------------------------------------ worker thread
    def _worker(state):
        tun, judge = state['tunnel'], state['judge']
        info = state['info']
        W = tun.W
        FT = W / tun.u0
        avg_start = (lbm.Judge.WARM_FT + 0.5) * FT
        max_steps = (lbm.Judge.WARM_FT + (6 if judge.precise else 4)) * FT
        t0 = time.time()
        chunk = 20
        try:
            while not state.get('stop'):
                F = np.zeros(3)
                for k in range(chunk):
                    keep = tun.steps >= avg_start and tun.steps % 4 == 0
                    F += tun.step(measure=True, keep_fields=keep)
                    if keep:
                        tun.add_to_average()
                judge.add(chunk, tun.coefficients(F / chunk))
                status, done = judge.judge()
                if tun.steps % 200 == 0 and not tun.healthy():
                    tun.damp = min(8.0, tun.damp * 1.6)
                    tun.set_viscosity()
                    tun.reset()
                    state['judge'] = judge = lbm.Judge(W, precise=judge.precise)
                    info['note'] = "Flow turned unstable; restarted with extra damping (%.1fx)." % tun.damp
                    continue
                dt = max(1e-6, time.time() - t0)
                info.update(status=status, progress=judge.progress, steps=tun.steps, rate=tun.steps * tun.N / dt / 1e6,
                            result=judge.result)
                if done:
                    info['finished'] = 'steady'
                    break
                if tun.steps >= max_steps:
                    info['finished'] = 'not steady'
                    info['note'] = "Stopped after %d passes of air without a steady reading; numbers are rough." % round(max_steps / FT)
                    break
            else:
                info['finished'] = 'stopped'
            # make sure there is a field to show
            if tun.avg is None:
                tun.step(measure=False, keep_fields=True)
                tun.add_to_average()
        except Exception as e:  # report to the UI instead of dying silently
            import traceback
            traceback.print_exc()
            info['error'] = str(e)
            info['finished'] = 'error'

    def _abort_run(kill=True):
        """Stop the current run immediately (used by Reset, file load and add-on unload)."""
        if not RUN:
            return
        RUN['stop'] = True
        runner = RUN.get('runner')
        if kill and runner is not None:
            runner.kill()
        th = RUN.get('thread')
        if th:
            th.join(timeout=5)
        RUN.clear()
        if bpy.app.timers.is_registered(_poll_timer):
            bpy.app.timers.unregister(_poll_timer)

    class _Stopped(Exception):
        pass

    def _zoom_coarse_pass(state, exe, cj, fine, log):
        """Zoom run, first pass: the whole tunnel on the coarse grid. Returns the case-file lines for the fine pass and
        the share of the total work this pass took (for the progress bar)."""
        info = state['info']
        cp = cj['plan']
        info.update(status='coarse pass: voxelizing the model')
        geo = fx_backend.prepare_geometry(cj['G'], cp)
        if state.get('stop'):
            raise _Stopped()
        fx_backend.write_case(os.path.dirname(os.path.dirname(exe)), cj['case_dir'], cp,
                              fx_backend.tunnel_to_fx(cj['G']), geo)
        cost_c, cost_f = float(cp.steps) * cp.N, float(fine.steps) * fine.N
        frac = cost_c / (cost_c + cost_f)
        runner = fx_backend.Runner(exe, cj['case_dir'], log=log)
        state['runner'] = runner
        runner.start()
        while not runner.done:
            time.sleep(0.4)
            if state.get('stop'):
                runner.stop()
                while not runner.done:
                    time.sleep(0.2)
                raise _Stopped()
            if runner.t > 0:
                el = time.time() - runner.start_time
                rate = runner.t * cp.N / max(1e-6, el)
                info['progress'] = frac * runner.progress
                info['rate'] = rate / 1e6
                info['eta'] = (runner.eta() or 0.0) + cost_f / max(rate, 1.0)
                info['status'] = 'coarse pass (whole tunnel)'
        if runner.device.get('memory_mb'):
            fx_backend.save_device_info(dict(runner.device))
        field = os.path.join(cj['case_dir'], 'field.bin')
        if not os.path.exists(field) or (runner.error and 'unstable' in runner.error):
            raise RuntimeError("Zoom run: the coarse pass failed: " + (runner.error or "no flow field written"))
        finfo = fx_backend.read_info(cj['case_dir'])
        res = fx_backend.coefficient_stats(fx_backend.read_forces(cj['case_dir']), cp,
                                           int(finfo.get('frontal_cells', runner.frontal or 1)))
        if res:
            info['coarse_cd'] = res['cd']
        return fine.nest_lines(field), frac

    def _fx_worker(state):
        """Background thread: get + build FluidX3D, run the case, read results (no bpy access here)."""
        info, job = state['info'], state['job']
        plan = job['plan']

        def log(s):
            info['last_log'] = s[-160:]

        try:
            info.update(status='getting FluidX3D', progress=0.0)
            fx_backend.clone(job['fx_dir'], log=log)
            if state.get('stop'):
                raise _Stopped()
            info.update(status='compiling FluidX3D (first time: about a minute)')
            exe = fx_backend.build(job['fx_dir'], job['precision'], log=log)
            if state.get('stop'):
                raise _Stopped()
            extra, frac = [], 0.0
            cj = job.get('coarse')
            if cj:
                extra, frac = _zoom_coarse_pass(state, exe, cj, plan, log)
            info.update(status='voxelizing the model' + (' (zoom box)' if cj else ''))
            t0 = time.time()
            geo = fx_backend.prepare_geometry(job['G'], plan, job['probes'], job['normals'])
            gi = geo['info']
            note = "Solid: %d cells (%.2f m³) in %.1f s." % (gi['solid_cells'], gi['volume_m3'], time.time() - t0)
            if gi.get('sealed'):
                note += (" The mesh has gaps (air leaked inside: %.2f m³); they were sealed automatically."
                         % gi.get('volume_open_m3', 0.0))
            if gi.get('filled'):
                note += (" The body had large openings (e.g. open wheel arches into an empty inside): the enclosed "
                         "space was filled (%.2f → %.2f m³)." % (gi.get('volume_before_fill_m3', 0.0), gi['volume_m3']))
            if gi.get('probes'):
                note += " Surface probes: %d%% placed." % round(100.0 * gi['probes_found'] / gi['probes'])
            info['note'] = (job.get('note', '') + ' ' + note).strip()
            if state.get('stop'):
                raise _Stopped()
            info.update(status='writing case')
            fx_backend.write_case(job['fx_dir'], job['case_dir'], plan, fx_backend.tunnel_to_fx(job['G']), geo,
                                  extra=extra)
            info.update(status='voxelizing on the GPU')
            runner = fx_backend.Runner(exe, job['case_dir'], log=log)
            state['runner'] = runner
            runner.start()
            stop_sent = False
            last_stats = 0.0
            while not runner.done:
                time.sleep(0.4)
                if state.get('stop') and not stop_sent:
                    runner.stop()
                    stop_sent = True
                    info['status'] = 'stopping - writing results'
                if runner.frontal and 'meta' in state:
                    state['meta']['frontal'] = runner.frontal
                if runner.t > 0:
                    el = time.time() - runner.start_time
                    info['progress'] = frac + (1.0 - frac) * runner.progress
                    info['rate'] = runner.t * plan.N / max(1e-6, el) / 1e6  # million cell updates per second
                    info['eta'] = runner.eta() or -1.0
                    if not stop_sent:
                        info['status'] = (('zoom: ' if cj else '') +
                                          ('warming up' if runner.t < plan.avg_start else 'averaging'))
                if runner.frontal and time.time() - last_stats > 2.0 and runner.t >= plan.avg_start:
                    last_stats = time.time()
                    res = fx_backend.coefficient_stats(fx_backend.read_forces(job['case_dir']), plan, runner.frontal)
                    if res:
                        info['result'] = res
                        info['drift'] = res['drift']
            if runner.device.get('memory_mb'):
                fx_backend.save_device_info(dict(runner.device))
            if runner.memory_error and not os.path.exists(os.path.join(job['case_dir'], 'field.bin')):
                d = runner.device
                if runner.memory_error == 'buffer':
                    msg = ("The grid needs a bigger single memory block than %s allows (%s MB). BIRDaero has stored "
                           "this limit: press Run again and the grid is planned to fit."
                           % (d.get('name', 'this GPU'), d.get('max_buffer_mb', '?')))
                else:
                    msg = ("%s ran out of memory for this grid (%s MB). BIRDaero now knows the GPU's real size: "
                           "press Run again, or lower 'GPU Memory to Use' in the add-on preferences."
                           % (d.get('name', 'The GPU'), d.get('memory_mb', '?')))
                raise RuntimeError(msg)
            if not os.path.exists(os.path.join(job['case_dir'], 'field.bin')):
                raise RuntimeError(runner.error or "FluidX3D finished without writing results.")
            if runner.error and 'unstable' in runner.error:
                raise RuntimeError("The simulation became unstable (NaN) after %d of %d steps, so there is no result. "
                                   "Try a finer quality, or check the model (Check Model) for parts touching the "
                                   "road." % (runner.t, runner.T))
            info['status'] = 'reading results'
            fld, solid, ds, samples = fx_backend.read_field(job['case_dir'])
            rho = fx_backend.read_probes(job['case_dir'])
            finfo = fx_backend.read_info(job['case_dir'])
            frontal = int(finfo.get('frontal_cells', runner.frontal or 1))
            state['meta']['frontal'] = frontal
            forces = fx_backend.read_forces(job['case_dir'])
            # averaging window; if stopped before it, coefficient_stats falls back to the second half of the run
            res = fx_backend.coefficient_stats(forces, plan, frontal) if len(forces) else None
            info['result'] = res
            if res:
                info['drift'] = res['drift']
            info['payload'] = dict(field=fld, solid=solid, ds=ds, samples=samples, rho=rho)
            if info.get('coarse_cd'):
                info['note'] = (info.get('note', '') + " Coarse pass (whole tunnel, %d cells along the model): raw Cd "
                                "%.3f." % (round(job['coarse']['plan'].L_cells), info['coarse_cd'])).strip()
            info['finished'] = 'stopped' if (runner.stopped or stop_sent) else 'done'
            if runner.t < plan.avg_start:
                info['note'] = "Stopped before averaging started: numbers and pictures are from a flow still forming."
        except _Stopped:
            info['finished'] = 'cancelled'
        except Exception as e:
            import traceback
            traceback.print_exc()
            info['error'] = str(e)
            info['finished'] = 'error'

    OF_STAGES = {'starting': 'starting OpenFOAM in WSL', 'blockMesh': 'background mesh (blockMesh)',
                 'decomposePar': 'splitting the domain for the cores', 'mesh': 'meshing around the model (snappyHexMesh)',
                 'snappyHexMesh': 'meshing around the model (snappyHexMesh)', 'checkMesh': 'checking the mesh',
                 'init': 'initialising the flow (potentialFoam)', 'done': 'copying results'}

    def _of_worker(state):
        """Background thread: find OpenFOAM in WSL, prepare + write the case, run it, read results (no bpy here)."""
        info, job = state['info'], state['job']

        def log(s):
            info['last_log'] = s[-160:]

        try:
            info.update(status='looking for OpenFOAM in WSL', progress=0.0)
            env = of_backend.find_openfoam()
            if 'error' in env:
                raise RuntimeError(env['error'] + " " + env['help'])
            info['env'] = "OpenFOAM v%s in WSL '%s', %d logical processors, %d GB" % (
                env['version'], env['distro'], env['cores'], env['mem_gb'])
            if state.get('stop'):
                raise _Stopped()
            cores = job['cores'] or max(1, env['cores'] // 2)
            info.update(status='preparing the geometry (outer skin, wheels, frontal area)')
            case = of_backend.Case(job['T'], job['speed'], job['quality'], job['ground'], job['spin'], cores,
                                   job['gap'], job['skin'], job['name'])
            # world -> sample-grid matrix (same convention as the FluidX3D field) for the visuals
            g = case.grid
            h, o, n = g['h'], g['origin'], g['n']
            off = case.offset
            g0 = np.array([o[0] + off[0], o[2] + off[1], off[2] - (o[1] + n[1] * h)])  # tunnel metres
            M = np.eye(4)
            M[:3, :3] = job['R_full'] * (job['mpu'] / h)
            M[:3, 3] = -g0 / h
            (bx0, by0, bz0), (bx1, by1, bz1) = case.box
            circles = []
            for w in case.wheels:
                c = np.array(w['c'], float)
                circles.append(dict(c=c, r=w['r'], z0=w['z0'], z1=w['z1']))
            info['meta_update'] = dict(M=M, dims=(int(n[0]), int(n[2]), int(n[1])), u0=0.1, m_per_cell=h,
                                       frontal=case.area / h ** 2, cross_cells=(by1 - by0) * (bz1 - bz0) / h ** 2,
                                       grid=dict(g, V=case.V), case_obj=case, wheel_circles=circles)
            info['grid_info'] = case.summary()
            if case.wheels:
                d = 2.0 * np.mean([w['r'] for w in case.wheels])
                info['wheel_info'] = "%d %s · Ø %.2f m" % (len(case.wheels), 'spinning' if case.spin else 'still', d)
            need = case.est_cells / 1e6 * 1.5
            notes = list(case.notes)
            if env['mem_gb'] and need > 0.9 * env['mem_gb']:
                notes.append("The mesh may need about %.0f GB of memory, but WSL has %d GB: choose a lower quality, "
                             "or give WSL more memory (memory= in %%UserProfile%%\\.wslconfig)." % (need, env['mem_gb']))
            info['note'] = " ".join([info['env'] + "."] + notes)
            if state.get('stop'):
                raise _Stopped()
            info.update(status='writing the OpenFOAM case')
            case.write(job['case_dir'])
            runner = of_backend.Runner(env, job['case_dir'], case.name, case.q['iters'], log=log)
            state['runner'] = runner
            runner.start()
            stop_sent = False
            last_fetch = time.time()
            while not runner.done:
                time.sleep(0.5)
                if state.get('stop') and not stop_sent:
                    runner.stop()
                    stop_sent = True
                    info['status'] = 'stopping - writing results' if runner.stage == 'solve' else 'stopping'
                info['progress'] = runner.progress
                info['eta'] = runner.eta() or -1.0
                if not stop_sent:
                    if runner.stage == 'solve':
                        info['status'] = 'solving: iteration %d of %d' % (runner.it, case.q['iters'])
                    else:
                        info['status'] = OF_STAGES.get(runner.stage, runner.stage)
                if runner.mesh_cells:  # real mesh size replaces the estimate
                    info['grid_info'] = "OpenFOAM %s: %.1f M cells, %d iterations on %d cores" % (
                        case.q['label'], runner.mesh_cells / 1e6, case.q['iters'], case.cores)
                if runner.stage in ('mesh', 'snappyHexMesh') and time.time() - last_fetch > 15.0:
                    last_fetch = time.time()
                    runner.mesh_phase()
                if runner.stage == 'solve' and runner.it > 50 and time.time() - last_fetch > 20.0:
                    last_fetch = time.time()
                    runner.fetch_coefficients()
                    res = of_backend.coefficient_stats(of_backend.read_coefficients(job['case_dir']), case.area)
                    if res:
                        info['result'] = dict(cd=res['cd'], cl=res['cl'], cs=res['cs'], se=res['se'], drift=res['drift'])
                        info['drift'] = res['drift']
            if stop_sent and runner.stage != 'solve' and runner.stage != 'done':
                raise _Stopped()
            if runner.error and not (stop_sent and runner.stage == 'solve'):
                raise RuntimeError(runner.error)
            if stop_sent and runner.stage != 'solve' and runner.stage != 'done':
                raise _Stopped()
            info['status'] = 'reading results'
            res = of_backend.coefficient_stats(of_backend.read_coefficients(job['case_dir']), case.area)
            if res is None:
                raise RuntimeError("OpenFOAM finished without force coefficients (see the logs in %s)" % job['case_dir'])
            info['result'] = dict(cd=res['cd'], cl=res['cl'], cs=res['cs'], se=res['se'], drift=res['drift'])
            info['drift'] = res['drift']
            fld, solid = of_backend.read_grid(job['case_dir'], dict(case.grid, V=case.V))
            Xf, pf = of_backend.read_surface_pressure(job['case_dir'])
            info['payload'] = dict(field=fld, solid=solid, faces=Xf, p=pf, case=case)
            if runner.notes:
                info['note'] = (info.get('note', '') + " " + " ".join(runner.notes)).strip()
            if fld is None or Xf is None:
                info['note'] = (info.get('note', '') + " Some flow samples were not written (see logs); numbers "
                                "are complete.").strip()
            info['finished'] = 'stopped' if stop_sent else 'done'
        except _Stopped:
            info['finished'] = 'cancelled'
        except Exception as e:
            import traceback
            traceback.print_exc()
            info['error'] = str(e)
            info['finished'] = 'error'

    def _of_finalize():
        """Main thread: OpenFOAM results -> LAST (flow grid for streamlines/slice, Cp per vertex for the colours)."""
        payload = RUN['info'].get('payload')
        if not payload:
            return None
        meta = dict(RUN['meta'])
        fld, solid, case = payload['field'], payload['solid'], payload['case']
        if solid is not None:
            meta['box'] = _solid_box(solid)
        cp = {}
        Xf, pf = payload['faces'], payload['p']
        if Xf is not None and len(Xf):
            from mathutils import kdtree, Vector
            R = meta['R_full']
            job = RUN['job']
            Tf = case.to_tunnel(Xf)
            Wf = (Tf / job['mpu']) @ R  # tunnel metres -> world (R_full is orthonormal)
            tree = kdtree.KDTree(len(Wf))
            for i, q in enumerate(Wf):
                tree.insert(Vector(q), i)
            tree.balance()
            V = case.V
            cpf = pf / (0.5 * V * V)
            far = 0.03 / job['mpu']  # vertices further than 3 cm from the sampled surface: no reading (interior parts)
            P = meta['probes']
            vals = np.full(len(P), np.nan)
            for i, q in enumerate(P):
                co, idx, dist = tree.find(Vector(q))
                if idx is not None and dist <= far:
                    vals[i] = cpf[idx]
            k = 0
            for name, n in meta['counts']:
                cp[name] = vals[k:k + n]
                k += n
        return dict(field=fld, solid=solid if solid is not None else np.zeros((1, 1, 1), bool), meta=meta,
                    targets=RUN['targets'], cp=cp)

    def _fx_finalize():
        """Main thread: turn a finished FluidX3D run into the LAST structure used by the visuals."""
        payload = RUN['info'].get('payload')
        if not payload:
            return None
        meta = dict(RUN['meta'])
        ds = payload['ds']
        S = np.diag([1.0 / ds, 1.0 / ds, 1.0 / ds, 1.0])
        meta['M'] = S @ meta['M']  # world -> down-sampled tunnel grid
        fld, solid = payload['field'], payload['solid']
        D, H, W = solid.shape
        meta['dims'] = (W, H, D)
        meta['box'] = _solid_box(solid)
        meta['M_full'] = np.array(RUN['meta']['M'])  # world -> full-resolution tunnel grid
        aero_res = None
        surf = None
        try:
            sf = fx_backend.read_surface_force(RUN['job']['case_dir'])
            if sf is not None:
                pos, Fc = sf
                cal = meta.get('cal') or 0.0
                aero_res = aero.analyse(pos, Fc, meta.get('frontal', 1), meta['u0'], meta['m_per_cell'],
                                        cal=cal if cal > 0 else 1.0)
                Minv = np.linalg.inv(meta['M_full'])
                to_w = lambda g: np.asarray(g, dtype=np.float64) @ Minv[:3, :3].T + Minv[:3, 3]
                for sp in aero_res['spots']:
                    sp['world'] = to_w(np.array(sp['pos'])).tolist()
                q = 0.5 * meta['u0'] ** 2 * max(1, meta.get('frontal', 1))
                surf = dict(grid=pos.astype(np.float32), cd=(Fc[:, 0] / q).astype(np.float32))
            sl, bw = fx_backend.read_slice_forces(RUN['job']['case_dir'])
            if sl is not None and aero_res is not None:
                aero_res['slice_bw'] = bw
                aero_res['slices'] = sl.astype(np.float32)
        except Exception:
            import traceback
            traceback.print_exc()
        cp = {}
        rho = payload['rho']
        if rho is not None:
            u0 = meta['u0']
            vals = np.where(rho > 0, (rho - 1.0) / 3.0 / (0.5 * u0 * u0), np.nan)
            k = 0
            for name, n in meta['counts']:
                cp[name] = vals[k:k + n]
                k += n
        return dict(field=fld, solid=solid, meta=meta, targets=RUN['targets'], cp=cp, aero=aero_res, surf=surf)

    def _cpu_finalize():
        tun = RUN['tunnel']
        return dict(field=tun.field(averaged=True), solid=tun.solid, meta=RUN['meta'], targets=RUN['targets'])

    def _solid_box(solid):
        if not solid.any():
            return None
        zz, yy, xx = np.nonzero(solid)
        return dict(xmin=int(xx.min()), xmax=int(xx.max()) + 1, ymin=int(yy.min()), ymax=int(yy.max()) + 1,
                    zmin=int(zz.min()), zmax=int(zz.max()) + 1)

    def _scene_settings():
        sc = bpy.data.scenes.get(RUN.get('scene', ''))
        return (sc, sc.birdaero) if sc else (None, None)

    def _tag_redraw():
        wm = bpy.context.window_manager
        if not wm:
            return
        for win in wm.windows:
            for area in win.screen.areas:
                if area.type == 'VIEW_3D':
                    # only the sidebar (progress, numbers): redrawing the whole view every 0.4 s re-rendered the
                    # viewport (Material Preview, earlier results' streamlines) and took GPU time from the solver -
                    # a 23-car batch slowed from 13 to ~50 min per car
                    for region in area.regions:
                        if region.type in ('UI', 'HEADER', 'TOOL_HEADER'):
                            region.tag_redraw()

    # published - calibrated Cd on ten combustion cars, by type (v0.7.1); v0.6.3 had one value, 0.08, from four cars
    COMBUSTION_DCD = 0.05
    COMBUSTION_TYPES = {'EFFICIENT': 0.02, 'STANDARD': COMBUSTION_DCD, 'SPORT': 0.08}
    CAL_V = 4  # stored factors with this version already include the current CAR_SHAPE_SCALE

    def _extra_cd(st):
        """Cd that the closed, smooth model leaves out (combustion cars: radiator airflow, rough underbody)."""
        if st.engine == 'FLUIDX3D' and st.calibration == 'CAR' and not st.electric_car:
            return COMBUSTION_TYPES.get(st.combustion_type, COMBUSTION_DCD)
        return 0.0

    def _car_cal(cal, calv):
        """Car-calibration factor of a stored result. Results from before v0.6.3 stored run 1's factor; scale it
        like the current table (Car factors are about 0.5, the bluff-body ones about 0.4)."""
        if cal and cal > 0.45:
            if not calv:
                return cal * fx_backend.CAR_SHAPE_SCALE
            if calv == 3:  # v0.6.3 - v0.7.0 stored the table scaled by 0.95
                return cal * fx_backend.CAR_SHAPE_SCALE / 0.95
        return cal

    def _calibrated_cd(st):
        return st.cd * _car_cal(st.cal, st.cal_v) + _extra_cd(st)

    def _calibrated_scale(st):
        """Factor from raw to calibrated drag force and power."""
        return _calibrated_cd(st) / st.cd if st.cd else (st.cal or 1.0)

    def _publish_numbers(st, res, meta):
        if not res:
            return
        V = meta['speed'] / 3.6
        qd = 0.5 * lbm.RHO_AIR * V * V
        A = meta['frontal'] * meta['m_per_cell'] ** 2
        st.cd, st.cl, st.cs = float(res['cd']), float(res['cl']), float(res['cs'])
        st.se_cd, st.se_cl = float(res['se'][0]), float(res['se'][1])
        st.area = A
        st.drag_n = st.cd * qd * A
        st.lift_n = st.cl * qd * A
        st.power_kw = st.drag_n * V / 1000.0
        if meta.get('cross_cells'):
            st.blockage = meta['frontal'] / meta['cross_cells']
        st.cal = meta.get('cal') or 0.0
        st.cal_v = CAL_V
        st.has_result = True

    def _record_history(st, meta, fin, run=''):
        import json
        try:
            hist = json.loads(st.history or "[]")
        except ValueError:
            hist = []
        hist.append(dict(run=run, case=meta.get('case', '?'), engine=st.engine,
                         quality={'FLUIDX3D': st.quality, 'OPENFOAM': st.of_quality}.get(st.engine, st.resolution), cells=round(meta.get('cells_along', 0)), speed=st.speed, ground=st.ground,
                         cd=round(st.cd, 4), se=round(st.se_cd, 4), cal=round(st.cal, 4), cl=round(st.cl, 4),
                         dcd=round(_extra_cd(st), 3), calv=CAL_V, ctype=('' if st.electric_car else st.combustion_type),
                         area=round(st.area, 3), drag=round(st.drag_n * (_calibrated_scale(st) if st.cal else 1.0), 1),
                         power=round(st.power_kw * (_calibrated_scale(st) if st.cal else 1.0), 2), status=fin,
                         time=time.strftime('%Y-%m-%d %H:%M')))
        st.history = json.dumps(hist[-200:])

    def _poll_timer():
        if not RUN:
            return None
        sc, st = _scene_settings()
        info = RUN['info']
        if st is not None:
            st.status = info.get('status', '')
            st.progress = info.get('progress', 0.0)
            st.rate = info.get('rate', 0.0)
            st.eta = info.get('eta', -1.0)
            st.drift = info.get('drift', 0.0)
            if RUN['kind'] == 'CPU':
                st.re_sim = RUN['tunnel'].sim_re
            st.note = info.get('note', st.note)
            if RUN.get('kind') == 'OF' and info.get('grid_info'):
                st.grid_info = info['grid_info']
            if info.get('meta_update') and not RUN.get('meta_applied'):
                RUN['meta_applied'] = True
                RUN['meta'].update(info['meta_update'])
                st.grid_info = info.get('grid_info', st.grid_info)
                st.re_sim = st.re_real
                st.wheel_info = info.get('wheel_info', '')
                if sc is not None:
                    try:
                        if st.show_tunnel:
                            _build_tunnel_box(sc, RUN['meta'])
                        _build_wheel_markers(sc, RUN['meta'].get('wheel_circles', []))
                    except Exception:
                        import traceback
                        traceback.print_exc()
            _publish_numbers(st, info.get('result'), RUN['meta'])
        _tag_redraw()
        if 'finished' not in info:
            return 0.4
        RUN['thread'].join(timeout=5)
        fin = info['finished']
        if fin in ('error', 'cancelled'):
            if st is not None:
                st.status = ('error: ' + info.get('error', '?')) if fin == 'error' else 'cancelled'
                if fin == 'error':
                    st.note = info.get('error', '')[:600]
            RUN.clear()
            _tag_redraw()
            return None
        payload = RUN['finalize']()
        if payload:
            LAST.clear()
            LAST.update(payload)
        if st is not None:
            st.status = {'steady': 'steady - done', 'not steady': 'finished (not steady)', 'done': 'done',
                         'stopped': 'stopped early'}.get(fin, fin)
            st.progress = 1.0 if fin in ('steady', 'done') else st.progress
            if payload:
                _publish_numbers(st, info.get('result'), LAST['meta'])
                _publish_insight(st, LAST.get('aero'), LAST['meta'].get('case', ''))
                rid = ''
                try:
                    _save_last(st)
                    rid = _archive_run(st)
                except Exception:
                    import traceback
                    traceback.print_exc()
                _record_history(st, LAST['meta'], fin, rid)
                st.shown_run = rid
                try:
                    build_outputs(sc, st)
                except Exception as e:
                    import traceback
                    traceback.print_exc()
                    st.status = 'visuals failed: %s' % e
        RUN.clear()
        _tag_redraw()
        return None

    # ------------------------------------------------------------------ output building
    def _collection(scene):
        name = _oname(scene, COLL_NAME)
        coll = bpy.data.collections.get(name)
        if coll is None:
            coll = bpy.data.collections.new(name)
        if coll.name not in scene.collection.children:
            try:
                scene.collection.children.link(coll)
            except RuntimeError:
                pass
        return coll

    def _replace_object(scene, name, mesh):
        old = bpy.data.objects.get(name)
        if old is not None:
            old_mesh = old.data
            bpy.data.objects.remove(old, do_unlink=True)
            if old_mesh and old_mesh.users == 0 and isinstance(old_mesh, bpy.types.Mesh):
                bpy.data.meshes.remove(old_mesh)
        obj = bpy.data.objects.new(name, mesh)
        _collection(scene).objects.link(obj)
        return obj

    def _remove_object(name):
        old = bpy.data.objects.get(name)
        if old is not None:
            m = old.data
            bpy.data.objects.remove(old, do_unlink=True)
            if m and m.users == 0 and isinstance(m, bpy.types.Mesh):
                bpy.data.meshes.remove(m)

    def _grid_to_world(meta):
        return Matrix(np.linalg.inv(meta['M']).tolist())

    def _material(name, builder):
        mat = bpy.data.materials.get(name)
        if mat is None:
            mat = bpy.data.materials.new(name)
            try:
                mat.use_nodes = True
            except Exception:
                pass
            builder(mat)
        return mat

    def _build_line_material(mat):
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new('ShaderNodeOutputMaterial'); out.location = (600, 0)
        em = nt.nodes.new('ShaderNodeEmission'); em.location = (400, 0)
        em.inputs['Strength'].default_value = 1.5
        at = nt.nodes.new('ShaderNodeAttribute'); at.location = (-400, 0)
        at.attribute_name = 'speed'
        mr = nt.nodes.new('ShaderNodeMapRange'); mr.location = (-200, 0)
        mr.inputs['From Max'].default_value = 1.6
        cr = nt.nodes.new('ShaderNodeValToRGB'); cr.location = (50, 0)
        _set_ramp(cr.color_ramp, fields.RAIN)
        nt.links.new(at.outputs['Fac'], mr.inputs['Value'])
        nt.links.new(mr.outputs['Result'], cr.inputs['Fac'])
        nt.links.new(cr.outputs['Color'], em.inputs['Color'])
        nt.links.new(em.outputs['Emission'], out.inputs['Surface'])

    def _build_attr_material(mat):
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new('ShaderNodeOutputMaterial'); out.location = (400, 0)
        em = nt.nodes.new('ShaderNodeEmission'); em.location = (200, 0)
        ca = nt.nodes.new('ShaderNodeVertexColor'); ca.location = (0, 0)
        ca.layer_name = 'BIRDaero'
        nt.links.new(ca.outputs['Color'], em.inputs['Color'])
        nt.links.new(em.outputs['Emission'], out.inputs['Surface'])
        mat.use_backface_culling = False

    PRESSURE_MAT = "BIRDaero Pressure"

    def _build_pressure_material(mat):
        """Cp per vertex (attribute 'birdaero_cp') -> the blue..red ramp of the legend; no reading -> grey.
        A shaded Principled surface with some emission, so the colours stay readable in any lighting."""
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new('ShaderNodeOutputMaterial'); out.location = (900, 0)
        bsdf = nt.nodes.new('ShaderNodeBsdfPrincipled'); bsdf.location = (550, 0)
        bsdf.inputs['Roughness'].default_value = 0.45
        bsdf.inputs['Emission Strength'].default_value = 0.35
        cp = nt.nodes.new('ShaderNodeAttribute'); cp.location = (-650, 80)
        cp.attribute_type = 'GEOMETRY'; cp.attribute_name = 'birdaero_cp'; cp.label = "Cp"
        ok = nt.nodes.new('ShaderNodeAttribute'); ok.location = (-650, -220)
        ok.attribute_type = 'GEOMETRY'; ok.attribute_name = 'birdaero_cp_valid'; ok.label = "Cp measured"
        mr = nt.nodes.new('ShaderNodeMapRange'); mr.location = (-400, 80)
        mr.name = mr.label = "Cp Range"
        mr.clamp = True
        cr = nt.nodes.new('ShaderNodeValToRGB'); cr.location = (-180, 80)
        _set_ramp(cr.color_ramp, fields.RAIN)
        mix = nt.nodes.new('ShaderNodeMix'); mix.location = (200, 0)
        mix.data_type = 'RGBA'
        a = next(i for i in mix.inputs if i.identifier == 'A_Color')
        b = next(i for i in mix.inputs if i.identifier == 'B_Color')
        a.default_value = (0.35, 0.35, 0.35, 1.0)
        res = next(o for o in mix.outputs if o.identifier == 'Result_Color')
        nt.links.new(cp.outputs['Fac'], mr.inputs['Value'])
        nt.links.new(mr.outputs['Result'], cr.inputs['Fac'])
        nt.links.new(ok.outputs['Fac'], mix.inputs['Factor'])
        nt.links.new(cr.outputs['Color'], b)
        nt.links.new(res, bsdf.inputs['Base Color'])
        nt.links.new(res, bsdf.inputs['Emission Color'])
        nt.links.new(bsdf.outputs['BSDF'], out.inputs['Surface'])

    def _update_cp_range(st):
        mat = bpy.data.materials.get(PRESSURE_MAT)
        node = mat.node_tree.nodes.get("Cp Range") if mat and mat.node_tree else None
        if node is not None:
            node.inputs['From Min'].default_value = st.cp_min
            node.inputs['From Max'].default_value = max(st.cp_max, st.cp_min + 0.01)
        _redraw_views()

    def _redraw_views(*_):
        try:
            for win in bpy.context.window_manager.windows:
                for area in win.screen.areas:
                    if area.type == 'VIEW_3D':
                        area.tag_redraw()
        except Exception:
            pass

    # ------------------------------------------------------------------ drag map, insight overlay (v0.8.0)
    DRAG_MAT = "BIRDaero Drag"
    DIVERGE = [(40, 70, 200), (140, 170, 240), (236, 236, 236), (245, 160, 120), (210, 40, 30)]
    INSIGHT_CACHE = {}

    def _build_drag_material(mat):
        """Relative drag per vertex (attribute 'birdaero_drag', -1..1): blue = pulls forward, red = costs drag."""
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new('ShaderNodeOutputMaterial'); out.location = (900, 0)
        bsdf = nt.nodes.new('ShaderNodeBsdfPrincipled'); bsdf.location = (550, 0)
        bsdf.inputs['Roughness'].default_value = 0.45
        bsdf.inputs['Emission Strength'].default_value = 0.35
        at = nt.nodes.new('ShaderNodeAttribute'); at.location = (-650, 80)
        at.attribute_type = 'GEOMETRY'; at.attribute_name = 'birdaero_drag'; at.label = "Drag"
        ok = nt.nodes.new('ShaderNodeAttribute'); ok.location = (-650, -220)
        ok.attribute_type = 'GEOMETRY'; ok.attribute_name = 'birdaero_drag_valid'
        mr = nt.nodes.new('ShaderNodeMapRange'); mr.location = (-400, 80)
        mr.clamp = True
        mr.inputs['From Min'].default_value = -1.0
        mr.inputs['From Max'].default_value = 1.0
        cr = nt.nodes.new('ShaderNodeValToRGB'); cr.location = (-180, 80)
        _set_ramp(cr.color_ramp, DIVERGE)
        mix = nt.nodes.new('ShaderNodeMix'); mix.location = (200, 0)
        mix.data_type = 'RGBA'
        a = next(i for i in mix.inputs if i.identifier == 'A_Color')
        b = next(i for i in mix.inputs if i.identifier == 'B_Color')
        a.default_value = (0.35, 0.35, 0.35, 1.0)
        res = next(o for o in mix.outputs if o.identifier == 'Result_Color')
        nt.links.new(at.outputs['Fac'], mr.inputs['Value'])
        nt.links.new(mr.outputs['Result'], cr.inputs['Fac'])
        nt.links.new(ok.outputs['Fac'], mix.inputs['Factor'])
        nt.links.new(cr.outputs['Color'], b)
        nt.links.new(res, bsdf.inputs['Base Color'])
        nt.links.new(res, bsdf.inputs['Emission Color'])
        nt.links.new(bsdf.outputs['BSDF'], out.inputs['Surface'])

    def _paint_drag(objs, surf, M_full, dx=None):
        """Drag contribution of the nearest surface cells at every vertex, smoothed over ~3 Fine cells (8 cm, also on
        Zoom's finer grid: dx = metres per cell) and scaled to -1..1 by the 98th percentile, as attribute
        'birdaero_drag' (+ colour attribute 'BIRDaero Drag')."""
        g = np.asarray(surf['grid'], dtype=np.float64)
        v = np.asarray(surf['cd'], dtype=np.float64)
        lo = np.floor(g.min(0)).astype(np.int64) - 4
        idx = np.floor(g).astype(np.int64) - lo
        shape = idx.max(0) + 5
        S = np.zeros(shape, dtype=np.float64)
        C = np.zeros(shape, dtype=np.float64)
        np.add.at(S, (idx[:, 0], idx[:, 1], idx[:, 2]), v)
        np.add.at(C, (idx[:, 0], idx[:, 1], idx[:, 2]), 1.0)

        def blur(a, r):
            for ax in range(3):
                b = a.copy()
                for k in range(1, r + 1):
                    b += np.roll(a, k, axis=ax) + np.roll(a, -k, axis=ax)
                a = b
            return a
        k1 = max(1, int(round(0.027 / dx))) if dx else 1
        k2 = max(3, int(round(0.08 / dx))) if dx else 3
        S1, C1 = blur(S, k1), blur(C, k1)
        S2, C2 = blur(S, k2), blur(C, k2)
        per_obj = []
        allv = []
        for obj in objs:
            me = obj.data
            nv = len(me.vertices)
            if nv == 0:
                per_obj.append(None)
                continue
            co = np.empty(nv * 3, dtype=np.float64)
            me.vertices.foreach_get('co', co)
            mw = np.array(obj.matrix_world)
            w = co.reshape(-1, 3) @ mw[:3, :3].T + mw[:3, 3]
            gv = w @ M_full[:3, :3].T + M_full[:3, 3]
            k = np.floor(gv).astype(np.int64) - lo
            inside = np.all((k >= 0) & (k < shape), axis=1)
            val = np.full(nv, np.nan)
            ki = k[inside]
            s1, c1 = S1[ki[:, 0], ki[:, 1], ki[:, 2]], C1[ki[:, 0], ki[:, 1], ki[:, 2]]
            s2, c2 = S2[ki[:, 0], ki[:, 1], ki[:, 2]], C2[ki[:, 0], ki[:, 1], ki[:, 2]]
            vv = np.where(c1 > 0, s1 / np.maximum(c1, 1), np.where(c2 > 0, s2 / np.maximum(c2, 1), np.nan))
            val[inside] = vv
            per_obj.append(val)
            allv.append(val[np.isfinite(val)])
        allv = np.concatenate(allv) if allv else np.zeros(1)
        # the nose's stagnation zone dominates the largest values; a square-root scale up to the 95th percentile keeps
        # the smaller contributions (mirrors, wheel arches, the rear) visible next to it
        scale = float(np.percentile(np.abs(allv), 95.0)) if allv.size else 1.0
        scale = scale if scale > 0 else 1.0
        for obj, val in zip(objs, per_obj):
            if val is None:
                continue
            me = obj.data
            nv = len(me.vertices)
            bad = ~np.isfinite(val)
            rel = np.clip(np.nan_to_num(val) / scale, -1.0, 1.0)
            rel = np.sign(rel) * np.sqrt(np.abs(rel))
            col = fields.srgb_to_linear(fields.ramp((rel + 1.0) / 2.0, DIVERGE))
            col[bad] = 0.35
            name = 'BIRDaero Drag'
            if name in me.color_attributes:
                me.color_attributes.remove(me.color_attributes[name])
            ca = me.color_attributes.new(name, 'FLOAT_COLOR', 'POINT')
            ca.data.foreach_set('color', np.concatenate([col, np.ones((nv, 1))], axis=1).astype(np.float32).ravel())
            for an, data in (('birdaero_drag', rel), ('birdaero_drag_valid', (~bad).astype(np.float64))):
                if an in me.attributes:
                    me.attributes.remove(me.attributes[an])
                me.attributes.new(an, 'FLOAT', 'POINT').data.foreach_set('value', data.astype(np.float32))
            me.update()

    def _set_active_colours(objs, view):
        name = 'BIRDaero Drag' if view == 'DRAG' else 'BIRDaero Cp'
        for obj in objs:
            if obj is None or obj.type != 'MESH':
                continue
            cas = obj.data.color_attributes
            ca = cas.get(name)
            if ca is not None:
                cas.active_color = ca
                # Solid view (Attribute colours) shows the default ("render") colour attribute, not the active one
                idx = next((i for i, c in enumerate(cas) if c.name == name), None)
                if idx is not None:
                    cas.render_color_index = idx

    def _switch_car_view(st):
        """Switch the measured models between pressure and drag map colours (material and Solid view colours)."""
        try:
            scene = bpy.context.scene
            objs = _pressure_objects(scene)
            if st.car_view == 'DRAG':
                objs = [o for o in objs if 'birdaero_drag' in o.data.attributes]
            _set_active_colours(objs, st.car_view)
            if objs and any('birdaero_materials' in o for o in objs):
                _apply_pressure_material(st, objs, None, DRAG_MAT if st.car_view == 'DRAG' else PRESSURE_MAT)
        except Exception:
            import traceback
            traceback.print_exc()
        _redraw_views()

    def _publish_insight(st, an, case):
        """Keep a compact copy of the drag analysis in the scene (survives saving the .blend)."""
        if not an:
            st.insight = ""
            return
        keep = dict(case=case, zones=an['zones'], spots=an['spots'], cal=an['cal'], total_raw=an['total_raw'],
                    xmin=an['geom']['xmin'], xmax=an['geom']['xmax'], dx=an.get('dx', 0.0), geom=an['geom'],
                    curve_x=[round(v, 4) for v in an['curve_x']], curve=[round(v, 5) for v in an['curve']],
                    electric=bool(st.electric_car))
        if an.get('slices') is not None:
            sl = np.asarray(an['slices'], dtype=np.float64)
            if len(sl) >= 4:  # where the drag still changed during averaging: last quarter minus first quarter
                n4 = max(1, len(sl) // 4)
                d = sl[-n4:].mean(0) - sl[:n4].mean(0)
                q = max(1e-12, abs(sl.mean(0).sum()))
                keep['drift_bins'] = (d / q).round(4).tolist()
                keep['slice_bw'] = int(an.get('slice_bw', 4))
        st.insight = json.dumps(keep)

    def _drift_where(ins):
        """Where along the car the drag changed most during averaging, in words (or '')."""
        bins, bw, dx = ins.get('drift_bins'), ins.get('slice_bw', 4), ins.get('dx', 0.0)
        if not bins or not dx:
            return ""
        k = int(np.argmax(np.abs(bins)))
        x = (k + 0.5) * bw  # tunnel cells along the flow
        if x < ins['xmin']:
            return "ahead of the nose"
        if x > ins['xmax']:
            return "at the tail"
        return "about %.1f m behind the nose" % ((x - ins['xmin']) * dx)

    def _insight(st):
        raw = st.insight
        if not raw:
            return None
        hit = INSIGHT_CACHE.get('raw')
        if hit is not None and hit[0] == raw:
            return hit[1]
        try:
            d = json.loads(raw)
        except ValueError:
            d = None
        INSIGHT_CACHE['raw'] = (raw, d)
        return d

    def _compare_data(st):
        raw = st.compare
        if not raw:
            return None
        hit = INSIGHT_CACHE.get('cmp')
        if hit is not None and hit[0] == raw:
            return hit[1]
        try:
            d = json.loads(raw)
        except ValueError:
            d = None
        INSIGHT_CACHE['cmp'] = (raw, d)
        return d

    INSIGHT_HANDLE = []

    def _draw_insight():
        try:
            _draw_insight_inner(bpy.context)
        except Exception:
            pass

    def _draw_insight_inner(context):
        import blf
        import gpu
        from gpu_extras.batch import batch_for_shader
        from bpy_extras.view3d_utils import location_3d_to_region_2d
        st = getattr(context.scene, 'birdaero', None)
        sp = context.space_data
        if st is None or sp is None or sp.type != 'VIEW_3D' or not sp.overlay.show_overlays:
            return
        ins = _insight(st)
        if not ins or not st.has_result:
            return
        region, rv3d = context.region, context.region_data
        s = context.preferences.system.ui_scale or 1.0
        fid = 0
        uni = gpu.shader.from_builtin('UNIFORM_COLOR')
        gpu.state.blend_set('ALPHA')
        blf.enable(fid, blf.SHADOW)
        blf.shadow(fid, 3, 0.0, 0.0, 0.0, 0.9)
        blf.shadow_offset(fid, 1, -1)

        def poly(pts, col, kind='LINE_STRIP', width=1.0):
            gpu.state.line_width_set(width)
            uni.uniform_float("color", col)
            batch_for_shader(uni, kind, {"pos": pts}).draw(uni)
            gpu.state.line_width_set(1.0)

        def rect(x, y, w, h, col):
            b = batch_for_shader(uni, 'TRIS', {"pos": [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]},
                                 indices=[(0, 1, 2), (0, 2, 3)])
            uni.uniform_float("color", col)
            b.draw(uni)
        # hot spots
        if st.show_spots and rv3d is not None:
            blf.size(fid, 12 * s)
            for i, spt in enumerate(ins.get('spots', [])[:5]):
                w = spt.get('world')
                if not w:
                    continue
                p2 = location_3d_to_region_2d(region, rv3d, w)
                if p2 is None:
                    continue
                r = 11 * s
                pts = [(p2.x + r * math.cos(a), p2.y + r * math.sin(a)) for a in np.linspace(0, 2 * math.pi, 25)]
                poly(pts, (1.0, 0.85, 0.1, 0.95), 'LINE_STRIP', 2.0)
                blf.color(fid, 1.0, 0.9, 0.2, 1.0)
                blf.position(fid, p2.x - 4 * s, p2.y - 5 * s, 0)
                blf.draw(fid, str(i + 1))
                blf.color(fid, 1.0, 1.0, 1.0, 1.0)
                blf.position(fid, p2.x + r + 4 * s, p2.y - 5 * s, 0)
                blf.draw(fid, "%s · %d%%" % (aero.ZONE_LABEL.get(spt.get('zone'), ''), round(spt.get('share', 0))))
        # drag build-up curve (bottom left)
        if st.show_curve and ins.get('curve'):
            cmpd = _compare_data(st)
            series = []
            if cmpd and cmpd.get('A') and cmpd.get('B') and ins.get('case') in (cmpd['A'].get('case'), cmpd['B'].get('case')):
                for key, col in (('A', (0.75, 0.75, 0.75, 0.9)), ('B', (1.0, 0.55, 0.15, 1.0))):
                    c = cmpd[key]
                    if c.get('curve'):
                        series.append((c['curve_x'], c['curve'], col, "%s %s" % (key, c['case'][:24])))
            if not series:
                series = [(ins['curve_x'], ins['curve'], (1.0, 0.55, 0.15, 1.0), ins.get('case', '')[:30])]
            W, H = 300 * s, 130 * s
            x0, y0 = 20 * s, 40 * s
            if region.width < W + 60 * s or region.height < H + 120 * s:
                return
            xmax = max(max(x) for x, _, _, _ in series) or 1.0
            allc = [v for _, c, _, _ in series for v in c] + [0.0]
            ymin, ymax = min(allc), max(allc)
            if ymax - ymin < 1e-6:
                ymax = ymin + 1e-3
            pad = 0.08 * (ymax - ymin)
            ymin, ymax = ymin - pad, ymax + pad
            rect(x0 - 8 * s, y0 - 22 * s, W + 16 * s, H + 46 * s, (0.08, 0.08, 0.08, 0.62))
            X = lambda v: x0 + W * v / xmax
            Y = lambda v: y0 + H * (v - ymin) / (ymax - ymin)
            poly([(x0, Y(0.0)), (x0 + W, Y(0.0))], (0.6, 0.6, 0.6, 0.6))
            poly([(x0, y0), (x0, y0 + H)], (0.6, 0.6, 0.6, 0.6))
            for xs, cs, col, _ in series:
                poly([(X(a), Y(b)) for a, b in zip(xs, cs)], col, 'LINE_STRIP', 2.0)
            blf.size(fid, 11 * s)
            blf.color(fid, 0.95, 0.95, 0.95, 1.0)
            blf.position(fid, x0, y0 + H + 8 * s, 0)
            blf.draw(fid, "Drag build-up, nose \u2192 tail (Cd%s)" % (" calibrated" if ins.get('cal', 1) != 1 else ""))
            blf.position(fid, x0, y0 - 16 * s, 0)
            blf.draw(fid, "0 m")
            lab = "%.1f m" % xmax
            blf.position(fid, x0 + W - blf.dimensions(fid, lab)[0], y0 - 16 * s, 0)
            blf.draw(fid, lab)
            yy = y0 + H - 14 * s
            for xs, cs, col, name in series:
                blf.color(fid, col[0], col[1], col[2], 1.0)
                blf.position(fid, x0 + 6 * s, yy, 0)
                blf.draw(fid, "%s  %.3f" % (name, cs[-1]))
                yy -= 14 * s
        blf.disable(fid, blf.SHADOW)
        gpu.state.blend_set('NONE')

    # ------------------------------------------------------------------ model check
    def _animated(obj):
        """The object, or a parent it moves with, gets its pose from an action or an unmuted NLA track."""
        o = obj
        while o is not None:
            ad = o.animation_data
            if ad is not None and (ad.action is not None or any(not t.mute for t in ad.nla_tracks)):
                return True
            o = o.parent
        return False

    def _check_parts(context, st, objs, parts, R_full, mpu, typed=False):
        """Run the model check on triangles already built for a run (or for the check button). mpu: metres per
        scene unit; typed: the length was set by hand (Real Length), so the scale check is skipped."""
        pts = []
        for o, t in zip(objs, parts):
            if len(t):
                pts.append((o.name, np.asarray(t, dtype=np.float64).reshape(-1, 3) @ R_full.T * mpu))
        anim = [o.name for o in objs if _animated(o)]
        issues, dims = modelcheck.check(pts, length_typed=typed, animated=anim)
        rd = None
        try:  # ride check: do all four tyres touch the ground the same way? (model axes, tunnel yaw/pitch left out)
            R_axes = _rotation(st)[0]
            T = np.concatenate([np.asarray(t, dtype=np.float64).reshape(-1, 3, 3) for t in parts if len(t)])
            res = ride.check((T @ R_axes.T) * mpu)
            lev, txt = ride.describe(res)
            if lev:
                issues.append((lev, txt, []))
            rd = dict(text=txt, level=res.get('level'), found=res.get('found', 0), front_mm=res.get('front_mm'),
                      side_mm=res.get('side_mm'), pitch_deg=res.get('pitch_deg'), roll_deg=res.get('roll_deg'),
                      ground_mm=(1000.0 * float(np.mean([w['y'] for w in res['wheels']])) if res['wheels'] else None))
        except Exception as e:  # never block a run because of the ride check
            print("BIRDaero ride check failed:", e)
        case = _case_name(objs, context.scene)
        st.check_result = json.dumps(dict(case=case, issues=issues, dims=dims, ride=rd, time=time.strftime('%H:%M')))
        return issues

    # ------------------------------------------------------------------ colour bar (viewport overlay)
    BAR_HANDLE = []
    SOLID_RANGE = (-1.5, 1.0)  # the fixed range of the 'BIRDaero Cp' colour attribute shown in Solid view

    def _bar_ticks(lo, hi):
        span = hi - lo
        step = 1.0
        for step in (0.1, 0.2, 0.25, 0.5, 1.0, 2.0, 5.0):
            if span / step <= 7 + 1e-6:
                break
        k0, k1 = math.ceil(lo / step - 1e-6), math.floor(hi / step + 1e-6)
        return [k * step for k in range(k0, k1 + 1)]

    def _bar_range(context, st):
        """(lo, hi, speed km/h or None) of what the viewport shows, or None when no pressure colours are shown."""
        sp = context.space_data
        if sp is None or sp.type != 'VIEW_3D' or not sp.overlay.show_overlays:
            return None
        if st.car_view == 'DRAG':
            dm = bpy.data.materials.get(DRAG_MAT)
            if sp.shading.type in ('MATERIAL', 'RENDERED') and dm is not None and dm.users > 0:
                return -1.0, 1.0, None
            if sp.shading.type == 'SOLID' and sp.shading.color_type == 'VERTEX' and st.has_result:
                return -1.0, 1.0, None
            return None
        mat = bpy.data.materials.get(PRESSURE_MAT)
        speed = mat.get('speed_kmh') if mat is not None else None
        if sp.shading.type in ('MATERIAL', 'RENDERED'):
            if mat is None or mat.users == 0:
                return None
            return st.cp_min, max(st.cp_max, st.cp_min + 0.01), speed
        if sp.shading.type == 'SOLID' and sp.shading.color_type == 'VERTEX' and st.has_result:
            return SOLID_RANGE[0], SOLID_RANGE[1], speed
        return None

    def _draw_colorbar():
        try:
            _draw_colorbar_inner(bpy.context)
        except Exception:
            pass

    def _draw_colorbar_inner(context):
        import blf
        import gpu
        from gpu_extras.batch import batch_for_shader
        st = getattr(context.scene, 'birdaero', None)
        if st is None or not st.show_colorbar:
            return
        rng = _bar_range(context, st)
        if rng is None:
            return
        lo, hi, speed = rng
        region = context.region
        prefs = context.preferences
        s = prefs.system.ui_scale or 1.0
        right = region.width
        if prefs.system.use_region_overlap:
            for r in context.area.regions:
                if r.type == 'UI' and r.width > 1 and r.alignment == 'RIGHT':
                    right -= r.width
        fid = 0
        fs = 11 * s
        blf.size(fid, fs)
        title = "Pressure (Cp)"
        top_w, bot_w = "high pressure", "suction"
        stops = fields.RAIN
        if st.car_view == 'DRAG':
            title, top_w, bot_w, stops, speed = "Drag map (relative)", "costs drag", "pulls forward", DIVERGE, None
        pa = None
        if speed:
            q = 0.5 * lbm.RHO_AIR * (float(speed) / 3.6) ** 2
            pa = "Cp 1 = %d Pa at %d km/h" % (round(q), round(float(speed)))
        ticks = _bar_ticks(lo, hi)
        labels = [("%+.2f" % t).rstrip('0').rstrip('.') if abs(t) > 1e-9 else "0" for t in ticks]
        labels = [l.replace('-', '−') for l in labels]
        pad, bar_w, gap = 8 * s, 16 * s, 6 * s
        lab_w = max(blf.dimensions(fid, l)[0] for l in labels) if labels else 0
        text_w = max(blf.dimensions(fid, t)[0] for t in [title, top_w, bot_w, "no reading"] + ([pa] if pa else []))
        block_w = max(bar_w + gap + lab_w, text_w) + 2 * pad
        line = fs * 1.45
        bar_h = max(120 * s, min(260 * s, region.height * 0.42))
        n_lines_below = 2 + (1 if pa else 0)  # "suction", "no reading", Pa
        block_h = pad + line * 2 + bar_h + line * n_lines_below + pad  # title + "high pressure" above the bar
        x0 = right - block_w - 14 * s
        y0 = 40 * s
        if x0 < 10 or region.height < block_h + 50 * s:
            return

        uni = gpu.shader.from_builtin('UNIFORM_COLOR')
        smooth = gpu.shader.from_builtin('SMOOTH_COLOR')

        def rect(x, y, w, h, col):
            b = batch_for_shader(uni, 'TRIS', {"pos": [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]},
                                 indices=[(0, 1, 2), (0, 2, 3)])
            uni.uniform_float("color", col)
            b.draw(uni)

        gpu.state.blend_set('ALPHA')
        rect(x0, y0, block_w, block_h, (0.08, 0.08, 0.08, 0.62))
        # text rows from the bottom up
        y = y0 + pad
        bx = x0 + pad
        rows_below = []
        if pa:
            rows_below.append(pa)
        rows_below += ["no reading", bot_w]
        text_pos = []
        for t in rows_below:
            text_pos.append((t, y))
            y += line
        sw_y = text_pos[-2][1] if len(text_pos) >= 2 else y0 + pad  # grey swatch beside "no reading"
        by0 = y + 2 * s
        by1 = by0 + bar_h
        # the gradient (fields.RAIN holds sRGB values, as the overlay is drawn in display space)
        n = 64
        vals = np.linspace(0.0, 1.0, n + 1)
        cols = fields.ramp(vals, stops)
        pos, col, idx = [], [], []
        for i in range(n + 1):
            yy = by0 + bar_h * vals[i]
            c = tuple(cols[i]) + (1.0,)
            pos += [(bx, yy), (bx + bar_w, yy)]
            col += [c, c]
        for i in range(n):
            a = 2 * i
            idx += [(a, a + 1, a + 3), (a, a + 3, a + 2)]
        batch_for_shader(smooth, 'TRIS', {"pos": pos, "color": col}, indices=idx).draw(smooth)
        frame = (0.9, 0.9, 0.9, 0.8)
        for (fx, fy, fw, fh) in ((bx - 1, by0 - 1, bar_w + 2, 1), (bx - 1, by1, bar_w + 2, 1),
                                 (bx - 1, by0, 1, bar_h), (bx + bar_w, by0, 1, bar_h)):
            rect(fx, fy, fw, fh, frame)
        # ticks
        blf.color(fid, 0.95, 0.95, 0.95, 1.0)
        blf.enable(fid, blf.SHADOW)
        blf.shadow(fid, 3, 0.0, 0.0, 0.0, 0.8)
        blf.shadow_offset(fid, 1, -1)
        th = blf.dimensions(fid, "0")[1]
        for t, l in zip(ticks, labels):
            yy = by0 + bar_h * (t - lo) / (hi - lo)
            rect(bx + bar_w, yy - 0.5 * s, 4 * s, max(1.0, s), frame)
            blf.position(fid, bx + bar_w + gap, yy - th / 2, 0)
            blf.draw(fid, l)
        # grey swatch for "no reading"
        rect(bx, sw_y - 1 * s, bar_w, th + 2 * s, (0.35 ** (1 / 2.2),) * 3 + (1.0,))
        for t, yy in text_pos:
            dx = bar_w + gap if t == "no reading" else 0
            blf.position(fid, bx + dx, yy, 0)
            blf.draw(fid, t)
        yy = by1 + 6 * s
        blf.position(fid, bx, yy, 0)
        blf.draw(fid, top_w)
        blf.size(fid, fs * 1.1)
        blf.position(fid, bx, yy + line, 0)
        blf.draw(fid, title)
        blf.disable(fid, blf.SHADOW)
        gpu.state.blend_set('NONE')

    def _apply_pressure_material(st, objs, speed=None, mat_name=None):
        """Put the pressure (or drag map) material on the measured objects through object-level material slots: the
        meshes' own materials are not touched, and the previous slot setup is stored on the object for restoring."""
        if (mat_name or PRESSURE_MAT) == DRAG_MAT:
            mat = _material(DRAG_MAT, _build_drag_material)
        else:
            mat = _material(PRESSURE_MAT, _build_pressure_material)
        if speed:
            mat['speed_kmh'] = float(speed)  # for the colour bar's Pa scale
        _update_cp_range(st)
        n = 0
        for obj in objs:
            if obj is None or obj.type != 'MESH' or 'birdaero_cp' not in obj.data.attributes:
                continue
            me = obj.data
            if 'birdaero_cp_valid' not in me.attributes:  # painted by an older version: grey colour = no reading
                nv = len(me.vertices)
                ok = np.ones(nv, dtype=np.float32)
                ca = me.color_attributes.get('BIRDaero Cp')
                if ca is not None and ca.domain == 'POINT' and len(ca.data) == nv:
                    c = np.empty(nv * 4, dtype=np.float32)
                    ca.data.foreach_get('color', c)
                    c = c.reshape(-1, 4)[:, :3]
                    ok[np.all(np.abs(c - 0.35) < 1e-4, axis=1)] = 0.0
                me.attributes.new('birdaero_cp_valid', 'FLOAT', 'POINT').data.foreach_set('value', ok)
            if 'birdaero_materials' not in obj:
                saved = [[sl.link, sl.material.name if (sl.link == 'OBJECT' and sl.material) else '']
                         for sl in obj.material_slots]
                added = 0
                if not obj.material_slots:
                    obj.data.materials.append(None)
                    added = 1
                obj['birdaero_materials'] = json.dumps(dict(slots=saved, added=added))
            for sl in obj.material_slots:
                sl.link = 'OBJECT'
                sl.material = mat
            n += 1
        return n

    def _restore_materials(objs=None):
        """Undo _apply_pressure_material (all objects that carry the stored slot setup by default)."""
        if objs is None:
            objs = [o for o in bpy.data.objects if 'birdaero_materials' in o]
        n = 0
        for obj in objs:
            raw = obj.get('birdaero_materials') if obj is not None else None
            if not raw:
                continue
            d = json.loads(raw)
            slots = list(obj.material_slots)
            for sl, (link, name) in zip(slots, d.get('slots', [])):
                sl.link = 'OBJECT'
                sl.material = bpy.data.materials.get(name) if name else None
                sl.link = link
            if d.get('added') and slots:
                sl = obj.material_slots[len(obj.material_slots) - 1]
                sl.link = 'OBJECT'
                sl.material = None
                sl.link = 'DATA'
                obj.data.materials.pop(index=len(obj.data.materials) - 1)
            del obj['birdaero_materials']
            n += 1
        return n

    def _pressure_objects(scene):
        """Objects with measured Cp: the last run's targets, else every mesh in the scene that carries Cp."""
        names = LAST.get('targets', []) if LAST else []
        objs = [bpy.data.objects.get(n) for n in names]
        objs = [o for o in objs if o is not None and o.type == 'MESH' and 'birdaero_cp' in o.data.attributes]
        if not objs:
            objs = [o for o in scene.objects if o.type == 'MESH' and 'birdaero_cp' in o.data.attributes]
        return objs

    def _set_ramp(ramp, stops):
        el = ramp.elements
        while len(el) > 1:
            el.remove(el[-1])
        cols = fields.srgb_to_linear(np.asarray(stops) / 255.0)
        n = len(stops)
        el[0].position = 0.0
        el[0].color = (*cols[0], 1.0)
        for k in range(1, n):
            e = el.new(k / (n - 1))
            e.color = (*cols[k], 1.0)

    def _tube_group():
        name = "BIRDaero Tubes"
        ng = bpy.data.node_groups.get(name)
        if ng is not None:
            return ng
        ng = bpy.data.node_groups.new(name, 'GeometryNodeTree')
        ng.interface.new_socket("Geometry", in_out='INPUT', socket_type='NodeSocketGeometry')
        r = ng.interface.new_socket("Radius", in_out='INPUT', socket_type='NodeSocketFloat')
        r.default_value = 0.12
        r.min_value = 0.0
        ng.interface.new_socket("Geometry", in_out='OUTPUT', socket_type='NodeSocketGeometry')
        N = ng.nodes
        gi = N.new('NodeGroupInput'); gi.location = (-600, 0)
        go = N.new('NodeGroupOutput'); go.location = (400, 0)
        m2c = N.new('GeometryNodeMeshToCurve'); m2c.location = (-400, 0)
        circ = N.new('GeometryNodeCurvePrimitiveCircle'); circ.location = (-200, -200)
        circ.inputs['Resolution'].default_value = 6
        c2m = N.new('GeometryNodeCurveToMesh'); c2m.location = (100, 0)
        # mesh -> curve drops materials, so put the streamline material back on the tubes
        sm = N.new('GeometryNodeSetMaterial'); sm.location = (250, 0)
        sm.inputs['Material'].default_value = _material("BIRDaero Streamlines", _build_line_material)
        L = ng.links
        L.new(gi.outputs[0], m2c.inputs['Mesh'])
        # the profile circle carries the radius itself (Curve to Mesh's use of curve radius differs between versions)
        L.new(gi.outputs[1], circ.inputs['Radius'])
        L.new(m2c.outputs['Curve'], c2m.inputs['Curve'])
        L.new(circ.outputs['Curve'], c2m.inputs['Profile Curve'])
        L.new(c2m.outputs['Mesh'], sm.inputs['Geometry'])
        L.new(sm.outputs['Geometry'], go.inputs[0])
        return ng

    def _build_tunnel_box(scene, meta):
        W, H, D = meta['dims']
        me = bpy.data.meshes.new("BIRDaero Tunnel")
        v = [(x, y, z) for z in (0, D) for y in (0, H) for x in (0, W)]
        e = [(0, 1), (2, 3), (4, 5), (6, 7), (0, 2), (1, 3), (4, 6), (5, 7), (0, 4), (1, 5), (2, 6), (3, 7)]
        me.from_pydata(v, e, [])
        obj = _replace_object(scene, _oname(scene, "BIRDaero Tunnel"), me)
        obj.matrix_world = _grid_to_world(meta)
        obj.hide_render = True
        obj.hide_select = True
        return obj

    def _build_wheel_markers(scene, circles, seg=32):
        """Wire cylinders on the detected wheels (circles in tunnel metres), placed in world space."""
        name = _oname(scene, "BIRDaero Wheels")
        if not circles:
            _remove_object(name)
            return None
        job = RUN.get('job', {})
        R, mpu = RUN['meta']['R_full'], job.get('mpu', 1.0)
        verts, edges = [], []
        a = np.linspace(0.0, 2.0 * np.pi, seg, endpoint=False)
        for w in circles:
            cx, cy, _ = w['c']
            for k, z in enumerate((w['z0'], w['z1'])):
                b = len(verts)
                verts += [(cx + w['r'] * np.cos(t), cy + w['r'] * np.sin(t), z) for t in a]
                edges += [(b + i, b + (i + 1) % seg) for i in range(seg)]
                if k:
                    edges += [(b - seg + i, b + i) for i in range(0, seg, seg // 8)]
            b = len(verts)
            verts += [(cx, cy, w['z0']), (cx, cy, w['z1'])]
            edges.append((b, b + 1))
        Wv = (np.array(verts) / mpu) @ R  # tunnel metres -> world
        me = bpy.data.meshes.new("BIRDaero Wheels")
        me.from_pydata([tuple(v) for v in Wv], edges, [])
        obj = _replace_object(scene, name, me)
        obj.hide_render = True
        obj.hide_select = True
        obj.show_in_front = True
        return obj

    def _build_streamlines(scene, st, fld, solid, meta):
        W, H, D = meta['dims']
        seeds = fields.rake(meta['box'], W, H, D, st.lines_y, st.lines_z)
        lines = fields.trace_streamlines(fld, solid, seeds)
        verts, edges, spd = [], [], []
        base = 0
        for P, S in lines:
            n = len(P)
            verts.append(P)
            spd.append(S / meta['u0'])
            idx = np.arange(base, base + n - 1)
            edges.append(np.stack([idx, idx + 1], axis=1))
            base += n
        me = bpy.data.meshes.new("BIRDaero Streamlines")
        if verts:
            V = np.concatenate(verts)
            E = np.concatenate(edges)
            me.vertices.add(len(V))
            me.vertices.foreach_set('co', V.astype(np.float32).ravel())
            me.edges.add(len(E))
            me.edges.foreach_set('vertices', E.astype(np.int32).ravel())
            me.update()
            a = me.attributes.new('speed', 'FLOAT', 'POINT')
            a.data.foreach_set('value', np.concatenate(spd).astype(np.float32))
        obj = _replace_object(scene, _oname(scene, "BIRDaero Streamlines"), me)
        obj.matrix_world = _grid_to_world(meta)
        me.materials.append(_material("BIRDaero Streamlines", _build_line_material))
        if st.line_radius > 0:
            ng = _tube_group()
            ident = None
            # set the group default BEFORE assigning the group: the modifier copies the default when it gets the
            # group, so setting it afterwards only took effect on the next update
            for item in ng.interface.items_tree:
                if getattr(item, 'in_out', '') == 'INPUT' and item.name == 'Radius':
                    item.default_value = st.line_radius
                    ident = item.identifier
            mod = obj.modifiers.new("Tubes", 'NODES')
            mod.node_group = ng
            if ident:
                try:  # per-modifier value as well
                    mod[ident] = st.line_radius
                except (TypeError, KeyError):
                    pass
            obj.update_tag()
        return obj

    def _build_slice(scene, st, fld, solid, meta):
        W, H, D = meta['dims']
        axis = st.slice_axis
        rows = H if axis == 'SIDE' else D
        across = D if axis == 'SIDE' else H
        k = min(across - 1, int(st.slice_pos * across))
        vals, S = fields.slice_values(fld, solid, axis, k, st.slice_mode, meta['u0'])
        vals = fields.fill_solid_2d(vals, S)  # no cut-out: the body hides the filled part, no stair-step gap
        if st.slice_mode == 'SPEED':
            col = fields.ramp((vals / 1.6).ravel())
        elif st.slice_mode == 'PRESSURE':
            col = fields.ramp(((vals + 1.5) / 2.5).ravel())
        else:
            col = fields.ramp((0.5 + vals * 2.4).ravel(), fields.SWIRL)
        xs = np.arange(W) + 0.5
        rs = np.arange(rows) + 0.5
        X, Rr = np.meshgrid(xs, rs)  # (rows, W)
        if axis == 'SIDE':
            V = np.stack([X, Rr, np.full_like(X, k + 0.5)], axis=-1)
        else:
            V = np.stack([X, np.full_like(X, k + 0.5), Rr], axis=-1)
        V = V.reshape(-1, 3)
        idx = np.arange(rows * W).reshape(rows, W)
        a, b, c, d = idx[:-1, :-1], idx[:-1, 1:], idx[1:, 1:], idx[1:, :-1]
        Fc = np.stack([a.ravel(), b.ravel(), c.ravel(), d.ravel()], axis=1)  # the full plane
        me = bpy.data.meshes.new("BIRDaero Slice")
        me.vertices.add(len(V))
        me.vertices.foreach_set('co', V.astype(np.float32).ravel())
        me.loops.add(Fc.size)
        me.loops.foreach_set('vertex_index', Fc.astype(np.int32).ravel())
        me.polygons.add(len(Fc))
        me.polygons.foreach_set('loop_start', (np.arange(len(Fc)) * 4).astype(np.int32))
        me.update()
        lin = fields.srgb_to_linear(col)
        ca = me.color_attributes.new('BIRDaero', 'FLOAT_COLOR', 'POINT')
        ca.data.foreach_set('color', np.concatenate([lin, np.ones((len(lin), 1))], axis=1).astype(np.float32).ravel())
        va = me.attributes.new('birdaero_value', 'FLOAT', 'POINT')
        va.data.foreach_set('value', np.nan_to_num(vals.ravel()).astype(np.float32))
        me.color_attributes.active_color = ca
        obj = _replace_object(scene, _oname(scene, "BIRDaero Slice"), me)
        obj.matrix_world = _grid_to_world(meta)
        me.materials.append(_material("BIRDaero Slice", _build_attr_material))
        return obj

    # ------------------------------------------------------------------ extra planes picked on the model
    PLANE_AXES = {'FRONT': 0, 'TOP': 1, 'SIDE': 2}  # grid axis normal to the plane (grid: x along the flow, y up)
    PLANE_PREFIX = "BIRDaero Plane"

    def _value_colours(vals, mode):
        if mode == 'SPEED':
            return fields.ramp((vals / 1.6).ravel())
        if mode == 'PRESSURE':
            return fields.ramp(((vals + 1.5) / 2.5).ravel())
        return fields.ramp((0.5 + vals * 2.4).ravel(), fields.SWIRL)

    def _plane_window(meta, axis):
        """Index ranges (x0, x1, y0, y1, z0, z1) of the region around the model that a plane shows."""
        W, H, D = meta['dims']
        b = meta.get('box')
        if not b:
            return 0, W, 0, H, 0, D
        L, Wd, Hh = b['xmax'] - b['xmin'], b['zmax'] - b['zmin'], b['ymax'] - b['ymin']
        x0, x1 = int(b['xmin'] - 0.5 * L), int(b['xmax'] + 1.5 * L)
        z0, z1 = int(b['zmin'] - 0.7 * Wd), int(b['zmax'] + 0.7 * Wd)
        y0, y1 = 0, int(b['ymax'] + (0.9 if axis == 'SIDE' else 0.7) * Hh)
        return max(0, x0), min(W, x1), y0, min(H, max(y1, 2)), max(0, z0), min(D, z1)

    def _plane_values(fld, solid, meta, axis, k, mode):
        """Values on a plane through grid layer k. Returns (vals (rows, cols), vertex grid coords (rows, cols, 3))."""
        x0, x1, y0, y1, z0, z1 = _plane_window(meta, axis)
        u0 = meta['u0']
        if axis == 'FRONT':    # x = k: rows z, cols y
            F, S = fld[z0:z1, y0:y1, k], solid[z0:z1, y0:y1, k]
            R, C = np.meshgrid(np.arange(z0, z1), np.arange(y0, y1), indexing='ij')
            V = np.stack([np.full(R.shape, k, float), C, R], axis=-1)
            curl = lambda F: np.gradient(F[..., 2], axis=1) - np.gradient(F[..., 1], axis=0)
        elif axis == 'TOP':    # y = k: rows z, cols x
            F, S = fld[z0:z1, k, x0:x1], solid[z0:z1, k, x0:x1]
            R, C = np.meshgrid(np.arange(z0, z1), np.arange(x0, x1), indexing='ij')
            V = np.stack([C, np.full(R.shape, k, float), R], axis=-1)
            curl = lambda F: np.gradient(F[..., 0], axis=0) - np.gradient(F[..., 2], axis=1)
        else:                  # z = k: rows y, cols x
            F, S = fld[k, y0:y1, x0:x1], solid[k, y0:y1, x0:x1]
            R, C = np.meshgrid(np.arange(y0, y1), np.arange(x0, x1), indexing='ij')
            V = np.stack([C, R, np.full(R.shape, k, float)], axis=-1)
            curl = lambda F: np.gradient(F[..., 1], axis=1) - np.gradient(F[..., 0], axis=0)
        F = np.asarray(F, dtype=np.float32)
        if mode == 'SPEED':
            vals = np.linalg.norm(F[..., :3], axis=-1) / u0
        elif mode == 'PRESSURE':
            vals = (F[..., 3] - 1.0) / 3.0 / (0.5 * u0 * u0)
        else:
            vals = curl(F) / u0
        vals = fields.fill_solid_2d(vals, S)
        return vals, V + 0.5

    def _plane_label(meta, axis, k):
        """World axis letter of the plane normal and the plane's world coordinate along it."""
        Minv = np.linalg.inv(meta['M'])
        g = PLANE_AXES[axis]
        n = Minv[:3, g]
        i = int(np.argmax(np.abs(n)))
        p = np.array([0.0, 0.0, 0.0, 1.0])
        p[g] = k + 0.5
        return "XYZ"[i], float((Minv @ p)[i])

    def _build_plane(scene, fld, solid, meta, axis, k, mode, name=None):
        W, H, D = meta['dims']
        k = int(min(max(k, 0), (W, H, D)[PLANE_AXES[axis]] - 1))
        vals, V = _plane_values(fld, solid, meta, axis, k, mode)
        rows, cols = vals.shape
        if rows < 2 or cols < 2:
            return None
        col = _value_colours(vals, mode)
        idx = np.arange(rows * cols).reshape(rows, cols)
        a, b, c, d = idx[:-1, :-1], idx[:-1, 1:], idx[1:, 1:], idx[1:, :-1]
        Fc = np.stack([a.ravel(), b.ravel(), c.ravel(), d.ravel()], axis=1)
        if name is None:
            letter, pos = _plane_label(meta, axis, k)
            name = _oname(scene, "%s %s %+.2f m" % (PLANE_PREFIX, letter, pos))
        old = bpy.data.objects.get(name)
        hidden = (old.hide_viewport, old.hide_render) if old is not None else None
        me = bpy.data.meshes.new(name)
        me.vertices.add(rows * cols)
        me.vertices.foreach_set('co', V.reshape(-1, 3).astype(np.float32).ravel())
        me.loops.add(Fc.size)
        me.loops.foreach_set('vertex_index', Fc.astype(np.int32).ravel())
        me.polygons.add(len(Fc))
        me.polygons.foreach_set('loop_start', (np.arange(len(Fc)) * 4).astype(np.int32))
        me.update()
        lin = fields.srgb_to_linear(col)
        ca = me.color_attributes.new('BIRDaero', 'FLOAT_COLOR', 'POINT')
        ca.data.foreach_set('color', np.concatenate([lin, np.ones((len(lin), 1))], axis=1).astype(np.float32).ravel())
        va = me.attributes.new('birdaero_value', 'FLOAT', 'POINT')
        va.data.foreach_set('value', np.nan_to_num(vals.ravel()).astype(np.float32))
        me.color_attributes.active_color = ca
        obj = _replace_object(scene, name, me)
        obj.matrix_world = _grid_to_world(meta)
        me.materials.append(_material("BIRDaero Slice", _build_attr_material))
        obj['bird_plane'] = json.dumps(dict(axis=axis, k=k, mode=mode, case=meta.get('case', '')))
        st = getattr(scene, 'birdaero', None)
        if hidden is not None:
            obj.hide_viewport, obj.hide_render = hidden
        elif st is not None and not st.show_planes:
            obj.hide_viewport = obj.hide_render = True
        return obj

    def _update_planes_visibility(st):
        for o in _plane_objects():
            o.hide_viewport = o.hide_render = not st.show_planes

    def _plane_short(name):
        return name.split(' (')[0].replace(PLANE_PREFIX + ' ', '')

    def _plane_objects(scene=None, case=None):
        out = []
        for o in bpy.data.objects:
            raw = o.get('bird_plane')
            if not raw:
                continue
            if case is not None:
                try:
                    if json.loads(raw).get('case', '') != case:
                        continue
                except ValueError:
                    continue
            out.append(o)
        return out

    def _rebuild_planes(scene, st, fld, solid, meta):
        for o in _plane_objects(case=meta.get('case', '')):
            d = json.loads(o['bird_plane'])
            _build_plane(scene, fld, solid, meta, d['axis'], d['k'], st.slice_mode, name=o.name)

    # ------------------------------------------------------------------ keeping the last result on disk
    META_KEEP = ('M_full', 'M', 'R_full', 'dims', 'box', 'u0', 'speed', 'case', 'm_per_cell', 'frontal', 'counts', 'cal',
                 'cells_along', 'cross_cells')

    def _result_path(case):
        safe = "".join(ch if ch.isalnum() or ch in "-_. " else "_" for ch in (case or 'model')).strip() or 'model'
        return os.path.join(fx_backend.data_root(), 'results', safe + '.pkl')

    def _save_last(st):
        """Keep the flow field of the last run on disk, so planes and visuals can be rebuilt after a restart."""
        import pickle
        if not LAST or LAST.get('field') is None:
            return
        meta = LAST['meta']
        path = _result_path(meta.get('case', ''))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        keep = {k: meta[k] for k in META_KEEP if k in meta}
        data = dict(version=1, field=np.asarray(LAST['field'], dtype=np.float16),
                    solid=np.asarray(LAST['solid'], dtype=bool), meta=keep,
                    targets=list(LAST.get('targets', [])), cp={k: np.asarray(v, dtype=np.float32)
                                                               for k, v in (LAST.get('cp') or {}).items()},
                    aero=LAST.get('aero'), surf=LAST.get('surf'))
        tmp = path + '.tmp'
        with open(tmp, 'wb') as f:
            pickle.dump(data, f, protocol=4)
        os.replace(tmp, path)
        st.result_file = path

    def _ensure_last(st):
        """LAST from memory, or loaded from the file the last run of this scene left on disk."""
        import pickle
        if LAST:
            return True
        path = st.result_file
        if not path or not os.path.exists(path):
            return False
        try:
            with open(path, 'rb') as f:
                data = pickle.load(f)
        except Exception:
            return False
        LAST.clear()
        LAST.update(field=data['field'].astype(np.float32), solid=data['solid'], meta=data['meta'],
                    targets=data.get('targets', []), cp=data.get('cp') or {}, aero=data.get('aero'),
                    surf=data.get('surf'))
        return True

    # ------------------------------------------------------------------ run library: every finished run kept
    # Each finished run is kept as <data>/results/runs/<id>.json (all numbers and settings of the run, the car it
    # belongs to, its meshes) plus <id>.pkl (its flow field, pressure and drag map). "Show" in the Results Library
    # brings back the car, the numbers and the visuals of exactly that run.
    RUN_KEYS = ('engine', 'quality', 'tunnel', 'ground', 'gap', 'calibration', 'electric_car', 'combustion_type',
                'resolution', 'forward_axis', 'speed', 'real_length', 'yaw', 'pitch', 'of_quality', 'wheel_info',
                'status', 'progress', 'has_result', 'cd', 'cl', 'cs', 'se_cd', 'se_cl', 'area', 'drag_n', 'lift_n',
                'power_kw', 're_real', 're_sim', 'blockage', 'rate', 'note', 'eta', 'cal', 'drift', 'grid_info',
                'case_dir', 'cal_v', 'insight', 'check_result')

    def _runs_dir():
        return os.path.join(fx_backend.data_root(), 'results', 'runs')

    def _run_settings(st):
        d = {}
        for k in RUN_KEYS:
            try:
                v = getattr(st, k)
                if hasattr(v, '__len__') and not isinstance(v, str):
                    v = list(v)
                json.dumps(v)
                d[k] = v
            except Exception:
                pass
        return d

    def _archive_run(st):
        """Keep this run (numbers, settings, car, flow field) under its own id. Returns the id, or ''."""
        import shutil
        if not LAST:
            return ''
        meta = LAST.get('meta', {})
        case = meta.get('case', '') or 'model'
        q = st.quality if st.engine == 'FLUIDX3D' else (st.of_quality if st.engine == 'OPENFOAM' else st.resolution)
        safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in case)[:40]
        rid = "%s_%s_%s" % (time.strftime('%Y%m%d-%H%M%S'), safe, q)
        d = _runs_dir()
        os.makedirs(d, exist_ok=True)
        pkl = os.path.join(d, rid + '.pkl')
        if st.result_file and os.path.exists(st.result_file):
            shutil.copyfile(st.result_file, pkl)
        rec = dict(id=rid, case=case, quality=q, engine=st.engine, time=time.strftime('%Y-%m-%d %H:%M'),
                   targets=list(LAST.get('targets', [])), pkl=pkl if os.path.exists(pkl) else '',
                   calibrated_cd=round(_calibrated_cd(st), 4) if st.cal else None, settings=_run_settings(st))
        zs = _zone_shares(LAST.get('aero'))
        if zs:
            rec['zones'] = zs  # the other cars' reference for "Where the Drag Comes From" (v0.9.5)
        with open(os.path.join(d, rid + '.json'), 'w', encoding='utf-8') as f:
            json.dump(rec, f, ensure_ascii=False, indent=1)
        return rid

    def _load_run(rid):
        path = os.path.join(_runs_dir(), rid + '.json')
        if not rid or not os.path.exists(path):
            return None
        with open(path, encoding='utf-8') as f:
            return json.load(f)

    def _zone_shares(an):
        """Share of the drag per area of one analysis, rounded, or None."""
        try:
            return {k: round(float(an['zones'][k]['share']), 2) for k in aero.ZONES}
        except (KeyError, TypeError, ValueError):
            return None

    FLEET_CACHE = {}

    def _fleet_records():
        """The kept runs' zone shares (one small read of the .json files, cached until the folder changes)."""
        d = _runs_dir()
        try:
            names = [fn for fn in os.listdir(d) if fn.endswith('.json')]
            stamp = (len(names), max((os.path.getmtime(os.path.join(d, fn)) for fn in names), default=0.0))
        except OSError:
            return []
        if FLEET_CACHE.get('stamp') == stamp:
            return FLEET_CACHE['recs']
        recs, missing = [], []
        for fn in sorted(names):
            try:
                with open(os.path.join(d, fn), encoding='utf-8') as f:
                    r = json.load(f)
            except (OSError, ValueError):
                continue
            if r.get('zones'):
                recs.append(dict(case=r.get('case'), quality=r.get('quality'), engine=r.get('engine', 'FLUIDX3D'),
                                 time=r.get('time', ''), zones=r['zones']))
            elif r.get('engine', 'FLUIDX3D') == 'FLUIDX3D' and r.get('pkl') and os.path.exists(r['pkl']):
                missing.append(fn)
        FLEET_CACHE.update(stamp=stamp, recs=recs, missing=missing)
        return recs

    def _fleet_missing():
        """Kept FluidX3D runs whose .json has no zone shares yet (made before v0.9.5), with a flow field to read them from."""
        _fleet_records()
        return FLEET_CACHE.get('missing', [])

    def _shown_case(st):
        """The car whose result is on show (to leave it out of its own reference)."""
        c = (LAST or {}).get('meta', {}).get('case', '') if LAST else ''
        if c:
            return c
        ins = _insight(st)
        return (ins or {}).get('case', '')

    def _find_layer_coll(lc, name):
        if lc.collection.name == name:
            return lc
        for c in lc.children:
            r = _find_layer_coll(c, name)
            if r is not None:
                return r
        return None

    def _layer_path(lc, name, path=()):
        if lc.collection.name == name:
            return path + (lc,)
        for c in lc.children:
            r = _layer_path(c, name, path + (lc,))
            if r:
                return r
        return ()

    def _show_case(context, case, targets):
        """Show only this car (hide the other cars next to it and the other cars' results), select it."""
        vl = context.view_layer
        root = vl.layer_collection
        path = _layer_path(root, case)
        if path:
            for lc in path[1:]:
                lc.exclude = False
                lc.hide_viewport = False
            parent = path[-2] if len(path) > 1 else None
            if parent is not None and parent is not root:
                for sib in parent.children:
                    if sib.collection.name != case:
                        sib.hide_viewport = True
        mine = "%s (%s)" % (COLL_NAME, case)
        for lc in root.children:
            n = lc.collection.name
            if n == mine:
                lc.exclude = False
                lc.hide_viewport = False
            elif n.startswith(COLL_NAME + " ("):
                lc.hide_viewport = True
        for o in context.selected_objects:
            o.select_set(False)
        objs = [bpy.data.objects.get(n) for n in targets]
        objs = [o for o in objs if o is not None]
        if not objs and case in bpy.data.collections:
            objs = [o for o in bpy.data.collections[case].all_objects if o.type == 'MESH']
        for o in objs:
            try:
                o.select_set(True)
            except RuntimeError:
                pass
        if objs:
            vl.objects.active = objs[0]
        _index_reset()
        return objs

    def _restore_run(context, rec):
        st = context.scene.birdaero
        LEN_STATE['auto'] = True
        try:
            for k, v in (rec.get('settings') or {}).items():
                if k not in RUN_KEYS:
                    continue
                try:
                    setattr(st, k, v)
                except Exception:
                    pass
        finally:
            LEN_STATE['auto'] = False
        st.length_case = _length_key(context, st) or st.length_case
        st.cal = _zoom_cal(st.quality, st.cal)
        LAST.clear()
        pkl = rec.get('pkl') or ''
        if pkl and os.path.exists(pkl):
            st.result_file = pkl
            _ensure_last(st)
        st.shown_run = rec.get('id', '')

    def _history_list(st):
        try:
            return json.loads(st.history or "[]")
        except ValueError:
            return []

    def _paint_pressure(fld, solid, meta, objs, measured=None):
        M = meta['M']
        Rg = meta['R_full']
        measured = measured or {}
        for obj in objs:
            me = obj.data
            nv = len(me.vertices)
            if nv == 0:
                continue
            pre = measured.get(obj.name)
            if pre is not None and len(pre) == nv:  # Cp measured at every vertex (FluidX3D probes, OpenFOAM surface)
                _write_cp(me, pre)
                continue
            if fld is None:
                continue
            co = np.empty(nv * 3, dtype=np.float64)
            me.vertices.foreach_get('co', co)
            co = co.reshape(-1, 3)
            nrm = np.empty(nv * 3, dtype=np.float64)
            try:
                me.vertex_normals.foreach_get('vector', nrm)
            except AttributeError:
                me.vertices.foreach_get('normal', nrm)
            nrm = nrm.reshape(-1, 3)
            mw = np.array(obj.matrix_world)
            wco = co @ mw[:3, :3].T + mw[:3, 3]
            nmat = np.linalg.inv(mw[:3, :3]).T
            wn = nrm @ nmat.T
            g = wco @ M[:3, :3].T + M[:3, 3]
            gn = wn @ Rg.T
            cp = fields.surface_cp(fld, solid, g, gn, meta['u0'])
            _write_cp(me, cp)

    def _write_cp(me, cp):
        """Store Cp as a colour attribute (red = high pressure, blue = suction; grey = no reading) and a float."""
        nv = len(me.vertices)
        cp = np.asarray(cp, dtype=np.float64)
        bad = ~np.isfinite(cp)
        col = fields.srgb_to_linear(fields.ramp((np.nan_to_num(cp) + 1.5) / 2.5))
        col[bad] = 0.35
        name = 'BIRDaero Cp'
        if name in me.color_attributes:
            me.color_attributes.remove(me.color_attributes[name])
        ca = me.color_attributes.new(name, 'FLOAT_COLOR', 'POINT')
        ca.data.foreach_set('color', np.concatenate([col, np.ones((nv, 1))], axis=1).astype(np.float32).ravel())
        me.color_attributes.active_color = ca
        if 'birdaero_cp' in me.attributes:
            me.attributes.remove(me.attributes['birdaero_cp'])
        a = me.attributes.new('birdaero_cp', 'FLOAT', 'POINT')
        a.data.foreach_set('value', np.nan_to_num(cp).astype(np.float32))
        if 'birdaero_cp_valid' in me.attributes:
            me.attributes.remove(me.attributes['birdaero_cp_valid'])
        v = me.attributes.new('birdaero_cp_valid', 'FLOAT', 'POINT')
        v.data.foreach_set('value', (~bad).astype(np.float32))
        me.update()

    def build_outputs(scene, st):
        if not LAST:
            return
        fld, solid, meta = LAST['field'], LAST['solid'], LAST['meta']
        errors = []

        def attempt(label, fn, *a):
            try:
                fn(*a)
            except Exception as e:
                import traceback
                traceback.print_exc()
                errors.append("%s: %s" % (label, e))

        if st.show_tunnel:
            attempt("tunnel", _build_tunnel_box, scene, meta)
        else:
            _remove_object(_oname(scene, "BIRDaero Tunnel"))
        if fld is None:  # OpenFOAM run without a sampled flow grid
            _remove_object(_oname(scene, "BIRDaero Streamlines"))
            _remove_object(_oname(scene, "BIRDaero Slice"))
        elif st.make_lines and meta.get('box'):
            attempt("streamlines", _build_streamlines, scene, st, fld, solid, meta)
        else:
            _remove_object(_oname(scene, "BIRDaero Streamlines"))
        if st.make_slice and fld is not None:
            attempt("slice", _build_slice, scene, st, fld, solid, meta)
        elif fld is not None:
            _remove_object(_oname(scene, "BIRDaero Slice"))
        if fld is not None:
            attempt("planes", _rebuild_planes, scene, st, fld, solid, meta)
        if st.make_pressure:
            objs = [bpy.data.objects.get(n) for n in LAST.get('targets', [])]
            objs = [o for o in objs if o is not None and o.type == 'MESH']
            attempt("pressure", _paint_pressure, fld, solid, meta, objs, LAST.get('cp'))
            if LAST.get('surf') is not None and meta.get('M_full') is not None:
                attempt("drag map", _paint_drag, objs, LAST['surf'], meta['M_full'],
                        meta.get('m_per_cell'))
            if st.pressure_material:
                attempt("pressure material", _apply_pressure_material, st, objs, meta.get('speed'),
                        DRAG_MAT if st.car_view == 'DRAG' else PRESSURE_MAT)
        if errors:
            raise RuntimeError("; ".join(errors))
        if st.make_pressure:
            # show colour attributes in Solid shading
            for win in bpy.context.window_manager.windows:
                for area in win.screen.areas:
                    if area.type == 'VIEW_3D':
                        for sp in area.spaces:
                            if sp.type == 'VIEW_3D' and sp.shading.type == 'SOLID':
                                sp.shading.color_type = 'VERTEX'
            _set_active_colours(objs, st.car_view)

    # ------------------------------------------------------------------ operators
    class BIRDAERO_OT_run(bpy.types.Operator):
        bl_idname = "birdaero.run"
        bl_label = "Run Wind Tunnel"
        bl_description = "Voxelize the selected meshes and run the air simulation in the background"

        @classmethod
        def poll(cls, context):
            return not RUN and bool(_targets(context))

        def execute(self, context):
            return _start_run(self, context, _targets(context))

    def _start_run(self, context, objs, lock=None):
        """Start a run on objs. lock (variant compare): dict(mn, mx, mpu) fixes the grid and the placement, so two
        designs at the same place in the scene are voxelized on exactly the same cells."""
        if True:
            st = context.scene.birdaero
            if lock is None:
                _sync_length(context, st)  # the selection may have changed since the panel last drew
            dg = context.evaluated_depsgraph_get()
            pairs = [(o, t) for o in objs for t in (_object_triangles(o, dg),) if len(t)]
            parts = [t for _, t in pairs]
            if not parts:
                self.report({'ERROR'}, "Selected meshes have no faces")
                return {'CANCELLED'}
            R_axes, R_full = _rotation(st)
            allT = np.concatenate(parts)
            ext_axes = (allT.reshape(-1, 3) @ R_axes.T)
            world_len = float(ext_axes[:, 0].max() - ext_axes[:, 0].min())
            unit = context.scene.unit_settings.scale_length or 1.0
            real_len = st.real_length * unit if st.real_length > 0 else world_len * unit
            if lock is not None:
                real_len = lock['mpu'] * world_len
            check_note = ""
            if st.check_before_run:
                try:
                    typed = abs(real_len - world_len * unit) > 0.005 * max(real_len, 1e-9)
                    issues = _check_parts(context, st, [o for o, _ in pairs], parts, R_full, real_len / world_len,
                                          typed)
                    bad = [i for i in issues if i[0] == 'ERROR']
                    if bad:
                        check_note = "Model check: %s - see Model Check." % bad[0][1]
                except Exception:
                    import traceback
                    traceback.print_exc()
            st.has_result = False
            st.note = ""
            st.drift = 0.0
            st.eta = -1.0
            st.re_real = st.speed / 3.6 * real_len / lbm.NU_AIR
            st.status = 'starting'
            st.progress = 0.0
            RUN.clear()
            RUN.update(info={}, stop=False, scene=context.scene.name, targets=[o.name for o in objs],
                       case=_case_name(objs, context.scene))
            if st.engine == 'FLUIDX3D':
                ok = _RunMethods._start_fx(self, context, st, objs, parts, allT, R_full, real_len / world_len,
                                               unit, lock)
            elif st.engine == 'OPENFOAM':
                ok = _RunMethods._start_of(self, context, st, objs, allT, R_full, real_len / world_len, unit)
            else:
                ok = _RunMethods._start_cpu(self, context, st, parts, allT, R_full, world_len, real_len)
            if not ok:
                RUN.clear()
                return {'CANCELLED'}
            if check_note:
                st.note = (check_note + " " + st.note).strip()
            # show the tunnel right away so the placement can be checked (OpenFOAM: once the geometry is prepared)
            if st.show_tunnel and 'dims' in RUN['meta']:
                _build_tunnel_box(context.scene, RUN['meta'])
            th = threading.Thread(target=RUN['target'], args=(RUN,), daemon=True)
            RUN['thread'] = th
            th.start()
            bpy.app.timers.register(_poll_timer, first_interval=0.3)
            return {'FINISHED'}

    class _RunMethods:
        def _start_cpu(self, context, st, parts, allT, R_full, world_len, real_len):
            W, H, D = lbm.RESOLUTIONS[st.resolution]
            G, M, s = voxel.place_triangles(allT, R_full, W, H, D, size=st.size, height=st.height)
            gparts, k = [], 0
            for p in parts:
                gparts.append(G[k:k + len(p)])
                k += len(p)
            t0 = time.time()
            solid, links, frontal, box = voxel.voxelize(gparts, W, H, D, keep_thin=st.keep_thin)
            if box is None:
                self.report({'ERROR'}, "The model did not produce any solid cells (too thin or too small?)")
                return False
            m_per_cell = real_len / (s * world_len)
            ref_cells = s * float(np.ptp((allT.reshape(-1, 3) @ R_full.T)[:, 0]))
            tun = lbm.Tunnel(W, H, D, solid, links, frontal, ref_cells, lbm.scaled_reynolds(min(200.0, max(10.0, st.speed))),
                             ground=(st.ground == 'MOVING'))
            judge = lbm.Judge(W, precise=st.precise)
            st.note = "Voxelized %d cells in %.1fs, %d wall links." % (int(solid.sum()), time.time() - t0, tun.n_links)
            st.blockage = frontal / (H * D)
            st.re_sim = tun.sim_re
            st.grid_info = "%d x %d x %d cells (CPU preview)" % (W, H, D)
            RUN.update(kind='CPU', tunnel=tun, judge=judge, target=_worker, finalize=_cpu_finalize,
                       meta=dict(M=M, R_full=R_full, dims=(W, H, D), u0=tun.u0, box=box, frontal=frontal,
                                 m_per_cell=m_per_cell, speed=st.speed, case=RUN['case']))
            return True

        def _start_of(self, context, st, objs, allT, R_full, mpu, unit):
            T = (allT.reshape(-1, 3) @ R_full.T * mpu).reshape(-1, 3, 3)  # tunnel axes, metres
            Pw, Nw, counts = _vertex_probes(objs)
            name = of_backend.re.sub(r'[^A-Za-z0-9_.-]+', '_', RUN['case'])[:60] or 'case'
            st.case_dir = os.path.join(fx_backend.data_root(), 'openfoam', name)
            st.grid_info = ""
            st.wheel_info = ""
            st.re_sim = st.re_real
            _remove_object(_oname(context.scene, "BIRDaero Wheels"))
            job = dict(T=T, speed=st.speed, quality=st.of_quality, ground=st.ground, spin=st.spin_wheels,
                       cores=st.of_cores, gap=st.gap * unit, skin=st.of_skin, name=name, case_dir=st.case_dir,
                       R_full=R_full, mpu=mpu)
            meta = dict(R_full=R_full, speed=st.speed, case=RUN['case'], probes=Pw, counts=counts, frontal=1,
                        m_per_cell=1.0, u0=0.1, box=None, cal=0.0, cells_along=0)
            RUN.update(kind='OF', job=job, target=_of_worker, finalize=_of_finalize, meta=meta)
            return True

        def _start_fx(self, context, st, objs, parts, allT, R_full, mpu, unit, lock=None):
            prefs = _prefs()
            fx_dir = bpy.path.abspath(prefs.fx_dir) if prefs and prefs.fx_dir else fx_backend.default_install_dir()
            fx_dir = os.path.normpath(fx_dir)
            precision = prefs.precision if prefs else 'FP16S'
            P = allT.reshape(-1, 3) @ R_full.T  # tunnel axes, world units
            mn, mx = P.min(0), P.max(0)
            if lock is not None:  # variant compare: the same grid and placement for both designs
                mn, mx, mpu = np.array(lock['mn']), np.array(lock['mx']), lock['mpu']
            budget_mb, buf_mb = _vram_budget()
            max_cells = fx_backend.max_cells_for_buffer(buf_mb, precision)
            zoom = bool(fx_backend.QUALITY.get(st.quality, {}).get('zoom'))
            plan = fx_backend.Plan(mx - mn, mpu, st.speed, budget_mb,
                                   fx_backend.QUALITY['ZOOM']['coarse'] if zoom else st.quality, st.tunnel, st.ground,
                                   st.gap * unit, precision, max_cells=max_cells)
            coarse_job, zoom_note = None, ""
            if zoom:  # coarse pass over the whole tunnel, then the fine box around the model
                s_c, t_c = plan.placement(mn, mx)
                Gc = (P * s_c + t_c).reshape(-1, 3, 3)
                lo, hi = fx_backend.NestPlan.box_for(plan, Gc.reshape(-1, 3).min(0), Gc.reshape(-1, 3).max(0))
                r, cut = fx_backend.NestPlan.ratio_for(plan, lo, hi, budget_mb, precision, max_cells)
                coarse_job = dict(plan=plan, G=Gc, case_dir=os.path.join(fx_dir, 'birdaero_case_coarse'))
                plan = fx_backend.NestPlan(plan, lo, hi, r, precision)
                if cut:
                    zoom_note = ("The zoom box does not fit the GPU memory budget at 360 cells along the model, so it "
                                 "has %d." % round(plan.L_cells))
            s, t = plan.placement(mn, mx)
            M = np.eye(4)
            M[:3, :3] = s * R_full
            M[:3, 3] = t
            G = (P * s + t).reshape(-1, 3, 3)
            Pw, Nw, counts = _vertex_probes(objs)
            Pg = Pw @ M[:3, :3].T + M[:3, 3]
            Ng = Nw @ R_full.T
            Ng /= np.maximum(np.linalg.norm(Ng, axis=1), 1e-12)[:, None]
            st.re_sim = plan.re
            st.blockage = plan.blockage
            st.grid_info = plan.summary()
            if zoom:
                cal, cal_note = fx_backend.calibration_zoom(st.calibration)
            else:
                cal, cal_note = fx_backend.calibration(st.calibration, plan.L_cells)
            notes = [zoom_note] if zoom_note else []
            if plan.reduced and plan.L_cells < 0.98 * fx_backend.QUALITY[st.quality].get('cells', plan.L_cells):
                if getattr(plan, 'limit', 'budget') == 'buffer':
                    notes.append("The %s grid needs a bigger single memory block than this GPU allows (%d MB), so "
                                 "it was coarsened to %d cells along the model." % (st.quality.title(), buf_mb,
                                                                                    round(plan.L_cells)))
                else:
                    notes.append("The %s grid does not fit the GPU memory budget (%d MB; see the add-on "
                                 "preferences), so it was coarsened to %d cells along the model."
                                 % (st.quality.title(), budget_mb, round(plan.L_cells)))
            if cal_note:
                notes.append(cal_note)
            st.note = " ".join(notes)
            st.case_dir = os.path.join(fx_dir, 'birdaero_case')
            meta = dict(M=M, R_full=R_full, dims=(plan.W, plan.H, plan.D), u0=plan.lbm_u, box=None, frontal=1,
                        m_per_cell=plan.dx, speed=st.speed, plan=plan, counts=counts, cross_cells=plan.H * plan.D,
                        cal=cal, case=RUN['case'], cells_along=plan.L_cells)
            job = dict(fx_dir=fx_dir, precision=precision, plan=plan, case_dir=st.case_dir, G=G, probes=Pg, normals=Ng,
                       note=st.note, coarse=coarse_job)
            RUN.update(kind='FX', job=job, target=_fx_worker, finalize=_fx_finalize, meta=meta)
            return True


    # ------------------------------------------------------------------ model check, variant compare (v0.8.0)
    class _Reporter:
        def report(self, kind, msg):
            print("BIRDaero:", msg)

    def _scale_for(context, st, objs, allT, R_axes):
        """Metres per scene unit for these objects: the Real Length typed for this model, else the scene units."""
        unit = context.scene.unit_settings.scale_length or 1.0
        ext = allT.reshape(-1, 3) @ R_axes.T
        world_len = float(ext[:, 0].max() - ext[:, 0].min()) or 1.0
        try:
            typed = json.loads(st.length_overrides or "{}").get(_case_name(objs, context.scene))
        except ValueError:
            typed = None
        if typed:
            return typed * unit / world_len, True
        return unit, False

    class BIRDAERO_OT_check_model(bpy.types.Operator):
        bl_idname = "birdaero.check_model"
        bl_label = "Check Model"
        bl_description = ("Check the selected model for open doors, floating parts, animated parts and a wrong scale "
                          "or nose direction")

        @classmethod
        def poll(cls, context):
            return bool(_targets(context))

        def execute(self, context):
            st = context.scene.birdaero
            objs = _targets(context)
            _sync_length(context, st)  # Real Length of this model, not of the one selected before
            dg = context.evaluated_depsgraph_get()
            pairs = [(o, t) for o in objs for t in (_object_triangles(o, dg),) if len(t)]
            if not pairs:
                self.report({'ERROR'}, "Selected meshes have no faces")
                return {'CANCELLED'}
            R_axes, R_full = _rotation(st)
            allT = np.concatenate([t for _, t in pairs])
            if st.real_length > 0:
                ext = allT.reshape(-1, 3) @ R_axes.T
                world_len = float(ext[:, 0].max() - ext[:, 0].min()) or 1.0
                unit = context.scene.unit_settings.scale_length or 1.0
                mpu, typed = st.real_length * unit / world_len, abs(st.real_length - world_len) > 0.005 * world_len
            else:
                mpu, typed = _scale_for(context, st, [o for o, _ in pairs], allT, R_axes)
            issues = _check_parts(context, st, [o for o, _ in pairs], [t for _, t in pairs], R_full, mpu, typed)
            n_err = sum(1 for i in issues if i[0] == 'ERROR')
            if not issues:
                self.report({'INFO'}, "Model check: no problems found")
            else:
                self.report({'WARNING'} if n_err else {'INFO'}, "Model check: %d problem(s), %d warning(s)"
                            % (n_err, len(issues) - n_err))
            _redraw_views()
            return {'FINISHED'}

    RIDE_PROP = 'birdaero_ride'  # custom property on the empty that carries a Level Car correction

    def _ride_roots(objs):
        """Top-most ancestors of the target meshes: what Level Car parents to its empty (the whole car, wheels
        included, also its hidden parts)."""
        tops = []
        for o in objs:
            t = o
            while t.parent is not None:
                t = t.parent
            if t not in tops:
                tops.append(t)
        return tops

    def _ride_empty_of(objs):
        for t in _ride_roots(objs or []):
            if RIDE_PROP in t:
                return t
        return None

    def _model_mpu(context, st, objs, allT, R_axes):
        if st.real_length > 0:
            ext = allT.reshape(-1, 3) @ R_axes.T
            world_len = float(ext[:, 0].max() - ext[:, 0].min()) or 1.0
            unit = context.scene.unit_settings.scale_length or 1.0
            return st.real_length * unit / world_len, abs(st.real_length - world_len) > 0.005 * world_len
        return _scale_for(context, st, objs, allT, R_axes)

    def _recheck(context, st, objs):
        dg = context.evaluated_depsgraph_get()
        pairs = [(o, t) for o in objs for t in (_object_triangles(o, dg),) if len(t)]
        if not pairs:
            return None
        R_axes, R_full = _rotation(st)
        allT = np.concatenate([t for _, t in pairs])
        mpu, typed = _model_mpu(context, st, [o for o, _ in pairs], allT, R_axes)
        return _check_parts(context, st, [o for o, _ in pairs], [t for _, t in pairs], R_full, mpu, typed)

    class BIRDAERO_OT_level_car(bpy.types.Operator):
        bl_idname = "birdaero.level_car"
        bl_label = "Level Car"
        bl_description = ("Tilt the selected car so all four tyres touch the ground plane (z = 0) the same way. The car "
                          "is parented to a 'BIRDaero Ride' empty that carries the correction (Undo Level takes it back)")
        bl_options = {'REGISTER', 'UNDO'}

        @classmethod
        def poll(cls, context):
            return bool(_targets(context)) and not RUN

        def execute(self, context):
            st = context.scene.birdaero
            objs = _targets(context)
            _sync_length(context, st)
            dg = context.evaluated_depsgraph_get()
            pairs = [(o, t) for o in objs for t in (_object_triangles(o, dg),) if len(t)]
            if not pairs:
                self.report({'ERROR'}, "Selected meshes have no faces")
                return {'CANCELLED'}
            R_axes, _ = _rotation(st)
            allT = np.concatenate([t for _, t in pairs])
            mpu, _typed = _model_mpu(context, st, [o for o, _ in pairs], allT, R_axes)
            res = ride.check((allT @ R_axes.T) * mpu)
            if res.get('normal') is None:
                self.report({'ERROR'}, "Ride check found %d of 4 tyres: can't level this model" % res.get('found', 0))
                return {'CANCELLED'}
            n_world = Vector((R_axes.T @ np.asarray(res['normal'])).tolist())
            pivot = Vector((R_axes.T @ (np.asarray(res['pivot']) / mpu)).tolist())
            rot = n_world.rotation_difference(Vector((0.0, 0.0, 1.0))).to_matrix().to_4x4()
            target = Vector((pivot.x, pivot.y, 0.0))  # contacts on the ground plane
            M = Matrix.Translation(target) @ rot @ Matrix.Translation(-pivot)
            roots = _ride_roots([o for o, _ in pairs])
            emp = next((t for t in roots if RIDE_PROP in t), None)
            if emp is None:
                case = _case_name([o for o, _ in pairs], context.scene)
                emp = bpy.data.objects.new("BIRDaero Ride (%s)" % case, None)
                emp.empty_display_type = 'ARROWS'
                emp.empty_display_size = 0.6
                colls = list(_collections_of(roots[0])) or [context.scene.collection]
                colls[0].objects.link(emp)
                emp.matrix_world = Matrix.Translation(pivot)
                emp[RIDE_PROP] = 1
                emp['birdaero_ride_orig'] = [v for row in Matrix.Translation(pivot) for v in row]
                context.view_layer.update()
            for t in roots:
                if t is emp:
                    continue
                mw = t.matrix_world.copy()
                t.parent = emp
                t.matrix_parent_inverse = emp.matrix_world.inverted()
                t.matrix_world = mw
            _index_reset()
            emp.matrix_world = M @ emp.matrix_world
            context.view_layer.update()
            issues = _recheck(context, st, objs) or []
            d = json.loads(st.check_result) if st.check_result else {}
            rd = d.get('ride') or {}
            self.report({'INFO'}, "Levelled by %.2f° pitch, %.2f° roll: %s" % (
                res['pitch_deg'] or 0.0, res['roll_deg'] or 0.0, rd.get('text', '')))
            _redraw_views()
            return {'FINISHED'}

    class BIRDAERO_OT_unlevel_car(bpy.types.Operator):
        bl_idname = "birdaero.unlevel_car"
        bl_label = "Undo Level"
        bl_description = "Put the car back the way it was imported (the Ride empty goes back to no correction)"
        bl_options = {'REGISTER', 'UNDO'}

        @classmethod
        def poll(cls, context):
            return _ride_empty_of(_targets(context)) is not None and not RUN

        def execute(self, context):
            st = context.scene.birdaero
            objs = _targets(context)
            emp = _ride_empty_of(objs)
            orig = emp.get('birdaero_ride_orig')
            if orig is None or len(orig) != 16:
                self.report({'ERROR'}, "This Ride empty has no stored original placement")
                return {'CANCELLED'}
            emp.matrix_world = Matrix([orig[0:4], orig[4:8], orig[8:12], orig[12:16]])
            context.view_layer.update()
            _recheck(context, st, objs)
            _redraw_views()
            return {'FINISHED'}

    class BIRDAERO_OT_select_parts(bpy.types.Operator):
        bl_idname = "birdaero.select_parts"
        bl_label = "Select"
        bl_description = "Select the parts named by this model check message"
        bl_options = {'REGISTER', 'UNDO'}
        names: StringProperty(default="[]")

        def execute(self, context):
            try:
                names = json.loads(self.names)
            except ValueError:
                names = []
            objs = [bpy.data.objects.get(n) for n in names]
            objs = [o for o in objs if o is not None]
            if not objs:
                self.report({'WARNING'}, "Those objects no longer exist")
                return {'CANCELLED'}
            for o in context.view_layer.objects:
                try:
                    o.select_set(False)
                except RuntimeError:
                    pass
            for o in objs:
                try:
                    o.select_set(True)
                except RuntimeError:
                    pass
            context.view_layer.objects.active = objs[0]
            return {'FINISHED'}

    CMP = {}  # variant compare in progress

    def _cmp_meshes(coll):
        return [o for o in coll.all_objects if o.type == 'MESH' and not _is_output(o) and len(o.data.polygons)]

    def _cmp_record(st, case):
        ins = _insight(st) or {}
        return dict(case=case, cd=st.cd, se=st.se_cd, drift=st.drift, cal=_car_cal(st.cal, st.cal_v) or 1.0,
                    area=st.area, cal_cd=_calibrated_cd(st) if st.cal > 0 else st.cd, extra=_extra_cd(st),
                    status=st.status, curve_x=ins.get('curve_x', []), curve=ins.get('curve', []),
                    zones={k: v['cd'] for k, v in (ins.get('zones') or {}).items()})

    def _compare_timer():
        if not CMP:
            return None
        if RUN:
            return 2.0
        sc = bpy.data.scenes.get(CMP.get('scene', ''))
        if sc is None:
            CMP.clear()
            return None
        st = sc.birdaero
        if not (st.status.startswith(('done', 'steady', 'stopped early', 'finished'))):
            st.cmp_state = "Stopped: run %s ended with '%s'" % (CMP['stage'], st.status)
            CMP.clear()
            _redraw_views()
            return None
        rec = _cmp_record(st, CMP['case_' + CMP['stage']])
        if CMP['stage'] == 'A':
            CMP['A'] = rec
            CMP['stage'] = 'B'
            objs = [bpy.data.objects.get(n) for n in CMP['objs_B']]
            objs = [o for o in objs if o is not None]
            st.cmp_state = "Running B: %s" % CMP['case_B']
            try:
                r = _start_run(_Reporter(), bpy.context, objs, CMP['lock'])
            except Exception as e:
                r = {'CANCELLED'}
                st.cmp_state = "Could not start B: %s" % e
            if r != {'FINISHED'}:
                CMP.clear()
                return None
            return 3.0
        A, B = CMP['A'], rec
        out = dict(A=A, B=B, time=time.strftime('%Y-%m-%d %H:%M'), speed=st.speed)
        st.compare = json.dumps(out)
        st.cmp_state = "done"
        CMP.clear()
        _redraw_views()
        return None

    class BIRDAERO_OT_compare(bpy.types.Operator):
        bl_idname = "birdaero.compare"
        bl_label = "Compare A vs B"
        bl_description = ("Run the baseline and the variant one after the other on exactly the same grid, and show "
                          "the difference in drag counts with its uncertainty and where along the car it comes from")

        @classmethod
        def poll(cls, context):
            st = context.scene.birdaero
            return (not RUN and not CMP and st.cmp_a is not None and st.cmp_b is not None and st.cmp_a != st.cmp_b
                    and st.engine == 'FLUIDX3D')

        def execute(self, context):
            st = context.scene.birdaero
            A, B = _cmp_meshes(st.cmp_a), _cmp_meshes(st.cmp_b)
            if not A or not B:
                self.report({'ERROR'}, "Both collections need mesh objects")
                return {'CANCELLED'}
            dg = context.evaluated_depsgraph_get()
            R_axes, R_full = _rotation(st)
            tA = [t for t in (_object_triangles(o, dg) for o in A) if len(t)]
            tB = [t for t in (_object_triangles(o, dg) for o in B) if len(t)]
            if not tA or not tB:
                self.report({'ERROR'}, "The meshes have no faces")
                return {'CANCELLED'}
            PA = np.concatenate(tA).reshape(-1, 3) @ R_full.T
            PB = np.concatenate(tB).reshape(-1, 3) @ R_full.T
            mn = np.minimum(PA.min(0), PB.min(0))
            mx = np.maximum(PA.max(0), PB.max(0))
            mpu, _ = _scale_for(context, st, A, np.concatenate(tA), R_axes)
            CMP.clear()
            CMP.update(scene=context.scene.name, stage='A', lock=dict(mn=mn.tolist(), mx=mx.tolist(), mpu=mpu),
                       objs_B=[o.name for o in B], case_A=_case_name(A, context.scene),
                       case_B=_case_name(B, context.scene))
            st.compare = ""
            st.cmp_state = "Running A: %s" % CMP['case_A']
            r = _start_run(self, context, A, CMP['lock'])
            if r != {'FINISHED'}:
                CMP.clear()
                st.cmp_state = ""
                return r
            bpy.app.timers.register(_compare_timer, first_interval=3.0)
            return {'FINISHED'}

    class BIRDAERO_OT_compare_stop(bpy.types.Operator):
        bl_idname = "birdaero.compare_stop"
        bl_label = "Cancel Compare"
        bl_description = "Stop the comparison after the current run (the run itself is stopped as well)"

        def execute(self, context):
            CMP.clear()
            context.scene.birdaero.cmp_state = "cancelled"
            if RUN:
                RUN['stop'] = True
            return {'FINISHED'}

    class BIRDAERO_OT_check_openfoam(bpy.types.Operator):
        bl_idname = "birdaero.check_openfoam"
        bl_label = "Check OpenFOAM"
        bl_description = "Look for OpenFOAM in WSL (takes a few seconds the first time WSL starts)"

        def execute(self, context):
            st = context.scene.birdaero
            env = of_backend.find_openfoam()
            if 'error' in env:
                st.of_env = env['error'] + " " + env['help']
                self.report({'WARNING'}, env['error'])
            else:
                st.of_env = "Found OpenFOAM v%s in WSL '%s': %d logical processors, %d GB memory." % (
                    env['version'], env['distro'], env['cores'], env['mem_gb'])
                self.report({'INFO'}, st.of_env)
            return {'FINISHED'}

    class BIRDAERO_OT_stop(bpy.types.Operator):
        bl_idname = "birdaero.stop"
        bl_label = "Stop"
        bl_description = "Stop the simulation and build visuals from the flow so far"

        @classmethod
        def poll(cls, context):
            return bool(RUN)

        def execute(self, context):
            RUN['stop'] = True
            return {'FINISHED'}

    class BIRDAERO_OT_update(bpy.types.Operator):
        bl_idname = "birdaero.update_visuals"
        bl_label = "Update Visuals"
        bl_description = "Rebuild streamlines, slice and surface colours from the last run (e.g. after moving the slice)"

        @classmethod
        def poll(cls, context):
            st = context.scene.birdaero
            return not RUN and (bool(LAST) or bool(st.result_file and os.path.exists(st.result_file)))

        def execute(self, context):
            if not _ensure_last(context.scene.birdaero):
                self.report({'WARNING'}, "The flow data of the last run is not available: run the simulation again")
                return {'CANCELLED'}
            build_outputs(context.scene, context.scene.birdaero)
            return {'FINISHED'}

    class BIRDAERO_OT_clear(bpy.types.Operator):
        bl_idname = "birdaero.clear"
        bl_label = "Clear Results"
        bl_description = ("Delete the BIRDaero objects and give the models their own materials back (the surface "
                          "pressure attributes stay on the meshes)")

        def execute(self, context):
            for n in [_oname(context.scene, b) for b in OUTPUT_NAMES] + list(OUTPUT_NAMES):
                _remove_object(n)
            for o in _plane_objects():
                _remove_object(o.name)
            _restore_materials()
            return {'FINISHED'}

    PICKER = {}  # the running plane picker: the Y/Z/X buttons switch it instead of starting a second one
    PICK_LABEL = dict(FRONT="cross-section (Y)", TOP="horizontal (Z)", SIDE="lengthwise (X)")
    PICK_KEYS = {'Y': 'FRONT', 'Z': 'TOP', 'X': 'SIDE'}

    def _picker_axis():
        """Axis of the running plane picker, or None."""
        op = PICKER.get('op')
        if op is None:
            return None
        try:
            return op._axis
        except (ReferenceError, AttributeError):
            PICKER.clear()
            return None

    def _inside(r, event):
        return r.x <= event.mouse_x < r.x + r.width and r.y <= event.mouse_y < r.y + r.height

    class BIRDAERO_OT_add_plane(bpy.types.Operator):
        bl_idname = "birdaero.add_plane"
        bl_label = "Add Plane"
        bl_description = ("Click on the model to add a flow plane through that point. Keep clicking to add more; "
                          "switch the plane with the Y / Z / X buttons or keys; Esc or right-click to finish. "
                          "Colours follow 'Show' (speed, pressure or swirl)")
        bl_options = {'REGISTER', 'UNDO'}

        axis: EnumProperty(name="Plane", items=[
            ('FRONT', "Cross-section", "Plane across the flow (a Y plane when the nose points along Y)"),
            ('TOP', "Horizontal", "Horizontal plane (Z)"),
            ('SIDE', "Lengthwise", "Vertical plane along the flow (an X plane when the nose points along Y)")])

        @classmethod
        def poll(cls, context):
            st = context.scene.birdaero
            return not RUN and (bool(LAST) or bool(st.result_file and os.path.exists(st.result_file)))

        def _status(self, context):
            try:
                context.workspace.status_text_set(
                    "BIRDaero: click on the model to add a %s plane  \u00b7  Y / Z / X: change plane  \u00b7  "
                    "Esc / right-click: done" % PICK_LABEL[self._axis])
            except Exception:
                pass
            _redraw_views()

        def invoke(self, context, event):
            if _picker_axis() is not None:  # a picker is already running: switch its plane instead
                PICKER['op']._axis = self.axis
                PICKER['op']._status(context)
                return {'CANCELLED'}
            st = context.scene.birdaero
            if not _ensure_last(st) or LAST.get('field') is None:
                self.report({'WARNING'}, "No flow data from the last run: run the simulation first")
                return {'CANCELLED'}
            self._axis = self.axis
            self.added = []
            PICKER['op'] = self
            context.window.cursor_modal_set('EYEDROPPER')
            self._status(context)
            context.window_manager.modal_handler_add(self)
            return {'RUNNING_MODAL'}

        def _finish(self, context):
            if PICKER.get('op') is self:
                PICKER.clear()
            context.window.cursor_modal_restore()
            try:
                context.workspace.status_text_set(None)
            except Exception:
                pass
            _redraw_views()
            if self.added:
                self.report({'INFO'}, "Added: " + ", ".join(self.added))
                return {'FINISHED'}
            return {'CANCELLED'}

        def _pick(self, context, event):
            """(hit location or None, True) for a click in a 3D view's drawing area; (None, False) elsewhere,
            including the sidebar, toolbar and headers that overlap the drawing area (Region Overlap)."""
            from bpy_extras import view3d_utils
            for area in context.window.screen.areas:
                if area.type != 'VIEW_3D' or not _inside(area, event):
                    continue
                win = None
                for region in area.regions:
                    if region.type == 'WINDOW':
                        win = region
                    elif region.width > 1 and region.height > 1 and _inside(region, event):
                        return None, False  # a panel or header over the view: the click belongs to the UI
                if win is None or not _inside(win, event):
                    return None, False
                rv3d = area.spaces.active.region_3d
                co = (event.mouse_x - win.x, event.mouse_y - win.y)
                origin = view3d_utils.region_2d_to_origin_3d(win, rv3d, co)
                direction = view3d_utils.region_2d_to_vector_3d(win, rv3d, co)
                dg = context.evaluated_depsgraph_get()
                for _ in range(16):  # look through the add-on's own objects (planes, streamlines, tunnel)
                    hit, loc, nrm, idx, obj, mw = context.scene.ray_cast(dg, origin, direction)
                    if not hit:
                        return None, True
                    if not _is_output(obj):
                        return loc, True
                    origin = loc + direction * 1e-3
                return None, True
            return None, False

        def modal(self, context, event):
            if event.value == 'PRESS':
                if event.type in {'ESC', 'RIGHTMOUSE'}:
                    return self._finish(context)
                if event.type in PICK_KEYS and not (event.ctrl or event.alt or event.shift or event.oskey):
                    self._axis = PICK_KEYS[event.type]
                    self._status(context)
                    return {'RUNNING_MODAL'}
            if event.type == 'LEFTMOUSE' and event.value == 'PRESS':
                loc, inside = self._pick(context, event)
                if not inside:
                    return {'PASS_THROUGH'}  # buttons, sidebar, other editors
                if loc is None:
                    self.report({'WARNING'}, "Nothing hit: click on the model")
                    return {'RUNNING_MODAL'}
                meta = LAST['meta']
                g = meta['M'] @ np.array([loc.x, loc.y, loc.z, 1.0])
                k = int(np.floor(g[PLANE_AXES[self._axis]]))
                obj = _build_plane(context.scene, LAST['field'], LAST['solid'], meta, self._axis, k,
                                   context.scene.birdaero.slice_mode)
                if obj is not None:
                    self.added.append(_plane_short(obj.name))
                return {'RUNNING_MODAL'}
            return {'PASS_THROUGH'}

    class BIRDAERO_OT_remove_planes(bpy.types.Operator):
        bl_idname = "birdaero.remove_planes"
        bl_label = "Remove Planes"
        bl_description = "Delete the planes added by clicking on the model (the main slice stays)"
        bl_options = {'REGISTER', 'UNDO'}

        def execute(self, context):
            objs = _plane_objects()
            for o in objs:
                _remove_object(o.name)
            self.report({'INFO'}, "Removed %d plane%s" % (len(objs), '' if len(objs) == 1 else 's'))
            return {'FINISHED'}

    class BIRDAERO_OT_remove_plane(bpy.types.Operator):
        bl_idname = "birdaero.remove_plane"
        bl_label = "Remove Plane"
        bl_description = "Delete this plane"
        bl_options = {'REGISTER', 'UNDO'}

        name: StringProperty()

        def execute(self, context):
            if bpy.data.objects.get(self.name) is None:
                return {'CANCELLED'}
            _remove_object(self.name)
            return {'FINISHED'}

    class BIRDAERO_OT_pressure_view(bpy.types.Operator):
        bl_idname = "birdaero.pressure_view"
        bl_label = "Pressure Colours"
        bl_description = "Switch the measured models between the pressure material and their own materials"
        bl_options = {'REGISTER', 'UNDO'}

        mode: EnumProperty(items=[('PRESSURE', "Pressure", "Show the pressure material on the measured models"),
                                  ('ORIGINAL', "Original", "Give the models their own materials back")])

        def execute(self, context):
            if self.mode == 'ORIGINAL':
                n = _restore_materials()
                self.report({'INFO'}, "Original materials restored on %d object%s" % (n, '' if n == 1 else 's'))
                return {'FINISHED'}
            objs = _pressure_objects(context.scene)
            if not objs:
                self.report({'WARNING'}, "No surface pressure yet: run a simulation with Surface Pressure on")
                return {'CANCELLED'}
            n = _apply_pressure_material(context.scene.birdaero, objs)
            for area in context.screen.areas:  # colours need Material Preview or Rendered shading
                if area.type == 'VIEW_3D':
                    for sp in area.spaces:
                        if sp.type == 'VIEW_3D' and sp.shading.type in ('SOLID', 'WIREFRAME'):
                            sp.shading.type = 'MATERIAL'
            self.report({'INFO'}, "Pressure material on %d object%s" % (n, '' if n == 1 else 's'))
            return {'FINISHED'}

    class BIRDAERO_OT_reset(bpy.types.Operator):
        bl_idname = "birdaero.reset"
        bl_label = "Reset"
        bl_description = ("Stop any run, clear the results and put every BIRDaero setting back to its default "
                          "(BIRDaero objects in the scene are kept; use the bin button in Visuals to delete them)")

        def invoke(self, context, event):
            return context.window_manager.invoke_confirm(self, event)

        def execute(self, context):
            _abort_run(kill=True)
            LAST.clear()
            st = context.scene.birdaero
            for p in st.bl_rna.properties:
                if p.identifier not in ('rna_type', 'length_overrides'):  # lengths typed per model are kept
                    st.property_unset(p.identifier)
            _tag_redraw()
            return {'FINISHED'}

    class BIRDAERO_OT_measure_length(bpy.types.Operator):
        bl_idname = "birdaero.measure_length"
        bl_label = "Use Measured Length"
        bl_description = ("Put the selected model's measured length (along the flow) into Real Length and forget a "
                          "length typed for this model")
        bl_options = {'REGISTER', 'UNDO'}

        @classmethod
        def poll(cls, context):
            return bool(_targets(context))

        def execute(self, context):
            st = context.scene.birdaero
            dims = _model_dims(context, st)
            if not dims:
                return {'CANCELLED'}
            st.length_case = ""
            st.real_length = 0.0  # forgets the typed length and fills in the measured one
            st.length_case = _length_key(context, st)
            return {'FINISHED'}

    # ------------------------------------------------------------------ panels
    def _sig2(v):
        if not math.isfinite(v):
            return '-'
        if abs(v) < 1e-9:
            return '0'
        if abs(v) >= 100:
            return '{:,.0f}'.format(float('%.2g' % v))
        return ('%#.2g' % v).rstrip('.')  # keep the 2nd significant figure: 2.0, not 2

    def _fmt_n(f):
        return ('%s kN' % _sig2(f / 1000)) if abs(f) >= 1000 else ('%s N' % _sig2(f))

    class BIRDAERO_PT_main(bpy.types.Panel):
        bl_space_type = 'VIEW_3D'
        bl_region_type = 'UI'
        bl_category = "BIRDaero"
        bl_label = "Wind Tunnel"

        def draw(self, context):
            st = context.scene.birdaero
            L = self.layout
            L.prop(st, "engine", text="")
            fx = st.engine == 'FLUIDX3D'
            of = st.engine == 'OPENFOAM'
            col = L.column(align=True)
            col.prop(st, "forward_axis")
            col.prop(st, "speed", text="Air Speed km/h")
            dims = _model_dims(context, st)
            if dims and st.length_case != _length_key(context, st):
                _sync_length_soon()  # a new model is selected: fill in its length (drawing can't change settings)
            row = col.row(align=True)
            row.prop(st, "real_length")
            row.operator("birdaero.measure_length", text="", icon='DRIVER_DISTANCE')
            if dims:
                lm, wm, hm = dims
                info = L.column(align=True)
                info.scale_y = 0.8
                info.label(text="Measured: L %.2f · W %.2f · H %.2f m" % (lm, wm, hm))
                unit = context.scene.unit_settings.scale_length or 1.0
                f = st.real_length * unit / lm if lm > 0 and st.real_length > 0 else 1.0
                if abs(f - 1.0) > 0.005:
                    info.label(text="Scaled \u00d7%.3f to the Real Length" % f, icon='INFO')
                info.label(text="(width includes mirrors)")
            L.separator()
            col = L.column(align=True)
            if fx:
                col.prop(st, "quality")
                col.prop(st, "tunnel")
                col.prop(st, "ground")
                sub = col.column(align=True)
                sub.active = st.ground != 'NONE'
                sub.prop(st, "gap")
                col.prop(st, "calibration")
                sub = col.column(align=True)
                sub.active = st.calibration == 'CAR'
                sub.prop(st, "electric_car")
                if not st.electric_car:
                    sub.prop(st, "combustion_type", text="")
            elif of:
                col.prop(st, "of_quality")
                col.prop(st, "ground")
                sub = col.column(align=True)
                sub.active = st.ground != 'NONE'
                sub.prop(st, "gap")
                sub = col.column(align=True)
                sub.active = st.ground == 'MOVING'
                sub.prop(st, "spin_wheels")
                col.prop(st, "of_skin")
                col.prop(st, "of_cores")
                r = L.row()
                r.operator("birdaero.check_openfoam", icon='CONSOLE')
                if st.of_env:
                    box = L.box()
                    for line in _wrap(st.of_env, _chars(context))[:10]:
                        box.label(text=line)
            else:
                col.prop(st, "resolution")
                col.prop(st, "size", slider=True)
                col.prop(st, "height", slider=True)
                col.prop(st, "ground")
            col = L.column(align=True)
            col.prop(st, "yaw")
            col.prop(st, "pitch")
            if st.engine == 'CPU':
                row = L.row(align=True)
                row.prop(st, "keep_thin", toggle=True)
                row.prop(st, "precise", toggle=True)
            L.separator()
            if RUN:
                L.prop(st, "progress", text=st.status or "running", slider=True)
                parts = []
                if st.rate:
                    parts.append(("%.0f M cell updates/s" if st.rate >= 100 else "%.1f M cells/s") % st.rate)
                if st.eta > 0:
                    parts.append("%d:%02d left" % (int(st.eta) // 60, int(st.eta) % 60))
                if parts:
                    L.label(text="  ·  ".join(parts))
                L.operator("birdaero.stop", icon='CANCEL', text="Stop (keep results so far)")
            else:
                _draw_check(L, context, st)
                n = len(_targets(context))
                r = L.row(align=True)
                r.scale_y = 1.3
                r.operator("birdaero.run", icon='PLAY',
                           text="Run on %d object%s" % (n, '' if n == 1 else 's') if n else "Select a mesh")
                r.operator("birdaero.reset", icon='LOOP_BACK', text="Reset")
                if st.status:
                    L.label(text=st.status)
            if st.grid_info:
                L.label(text=st.grid_info, icon='MESH_GRID')
            if st.note:
                box = L.box()
                for line in _wrap(st.note, _chars(context))[:12]:
                    box.label(text=line)
            if (of or fx) and RUN and RUN.get('info', {}).get('last_log') and (of or st.status.startswith(('getting', 'compiling'))):
                L.label(text=RUN['info']['last_log'][:60], icon='CONSOLE')

    class BIRDAERO_PT_results(bpy.types.Panel):
        bl_space_type = 'VIEW_3D'
        bl_region_type = 'UI'
        bl_category = "BIRDaero"
        bl_label = "Results"
        bl_parent_id = "BIRDAERO_PT_main"

        def draw(self, context):
            st = context.scene.birdaero
            L = self.layout
            if not st.has_result:
                L.label(text={'FLUIDX3D': "Numbers appear once the averaging starts",
                              'OPENFOAM': "Numbers appear while OpenFOAM solves"}.get(st.engine,
                                                                                  "Numbers appear once the wake has formed"))
                if st.blockage:
                    L.label(text="Blockage %d%%%s" % (round(st.blockage * 100), "  (high: lower the scale)" if st.blockage > 0.1 else ""))
                return
            col = L.column(align=True)

            def row(label, value):
                sp = col.split(factor=0.5)
                sp.label(text=label)
                sp.label(text=value)

            if st.engine == 'FLUIDX3D' and st.drift > 0.10 and not RUN:
                warn = L.box()
                warn.alert = True
                warn.label(text="Not converged: drag still changing (%.0f%%)" % (100 * st.drift), icon='ERROR')
            # coefficients are dimensionless (no unit); forces and power carry units
            if st.engine == 'FLUIDX3D' and st.cal > 0:
                r = col.split(factor=0.5)
                r.label(text="Calibrated Cd")
                r.label(text="≈ %.3f" % _calibrated_cd(st), icon='CHECKMARK')
                if _extra_cd(st):
                    sub = col.row()
                    sub.scale_y = 0.7
                    sub.label(text="incl. +%.2f combustion engine (%s)" % (_extra_cd(st), st.combustion_type.title()))
                if st.quality in ('FINE', 'STANDARD', 'PREVIEW') and st.calibration == 'CAR' and _calibrated_cd(st) < 0.255:
                    # 17-car check (Dec 2026): cars published at 0.23 or lower read ~+15 % at Fine, ~0 % with Fine Zoom
                    sub = col.row()
                    sub.scale_y = 0.7
                    sub.label(text="Low-drag car: Fine reads ~0.03 high here; Fine Zoom is closer", icon='INFO')
                f = _calibrated_scale(st)
                row("Calibrated drag", "%s · %s kW" % (_fmt_n(st.drag_n * f), _sig2(st.power_kw * f)))
                col.separator()
            row("Drag coeff. Cd" + (" (raw)" if st.engine == 'FLUIDX3D' and st.cal > 0 else ""),
                "%.3f ± %.3f" % (st.cd, st.se_cd))
            row(("Downforce" if st.cl < 0 else "Lift") + " coeff. Cl", "%.3f ± %.3f" % (st.cl, st.se_cl))
            row("Side coeff. Cs", "%.3f" % st.cs)
            col.separator()
            row("Frontal area", "%s m²" % _sig2(st.area))
            if st.engine == 'OPENFOAM' and st.wheel_info:
                row("Wheels", st.wheel_info)
            row("Drag force", _fmt_n(st.drag_n))
            row("Drag power", "%s kW" % _sig2(st.power_kw))
            row("Downforce" if st.lift_n < 0 else "Lift force", _fmt_n(abs(st.lift_n)))
            col.separator()
            if st.engine == 'OPENFOAM':
                row("Reynolds", "%s (full scale)" % _sig_k(st.re_real))
            else:
                row("Reynolds", "%s (sim %s)" % (_sig_k(st.re_real), _sig_k(st.re_sim)))
            row("Blockage", "%d %%" % round(st.blockage * 100))
            if st.drift > 0:
                row("Settled", ("yes (%.1f%% drift)" if st.drift < 0.02 else "not yet (%.0f%% drift)") % (st.drift * 100))
            box = L.box()
            if st.engine == 'FLUIDX3D':
                msg = ("FluidX3D LES at the real Reynolds number, without a wall model: raw drag reads about 2x "
                       "high. 'Calibrated' scales it by a reference test at this quality (Car: DrivAer car; Bluff "
                       "body: Ahmed body); use Standard or Fine. Lift and pressure colours are uncalibrated. "
                       "Compare designs at the same settings.")
            elif st.engine == 'OPENFOAM':
                msg = ("OpenFOAM steady RANS (k-omega SST, wall functions) at full scale: Cd is used as computed, "
                       "no calibration. Well-meshed detailed car models typically land within a few percent of the "
                       "wind tunnel; game models add their own error (missing underbody or grille detail).")
            else:
                msg = ("Quick CPU preview at a scaled-down Reynolds number: simple shapes read about 25% low to "
                       "18% high, car-like shapes 2-3x (or more) too high. Use it for flow pictures.")
            for line in _wrap(msg, _chars(context)):
                box.label(text=line)

            # short explanation of each value, folded away by default
            hr = L.row()
            hr.alignment = 'LEFT'
            hr.prop(st, "show_help", icon='TRIA_DOWN' if st.show_help else 'TRIA_RIGHT', emboss=False)
            if st.show_help:
                hb = L.box()
                items = {'FLUIDX3D': RESULT_HELP_FX, 'OPENFOAM': RESULT_HELP_OF}.get(st.engine, RESULT_HELP_CPU)
                for i, (title, text) in enumerate(items):
                    if i:
                        hb.separator(factor=0.4)
                    hb.label(text=title, icon='DOT')
                    c = hb.column(align=True)
                    c.scale_y = 0.8
                    for line in _wrap(text, _chars(context) - 3):
                        c.label(text="   " + line)


    def _draw_ride(box, context, rd, tg):
        """Ride line of the model check: level or not, with Level Car (and Undo when a correction is applied)."""
        emp = _ride_empty_of(tg)
        if not rd and emp is None:
            return
        col = box.column(align=True)
        col.scale_y = 0.8
        if rd:
            ok = rd.get('level')
            for i, ln in enumerate(_wrap(rd.get('text', ''), _chars(context, 80))[:3]):
                col.label(text=ln, icon=('CHECKMARK' if ok else ('ERROR' if ok is False else 'INFO')) if i == 0
                          else 'BLANK1')
            g = rd.get('ground_mm')
            if g is not None and abs(g) >= 2.0:
                col.label(text="Tyres %.0f mm %s the ground plane (z = 0)" % (abs(g), "above" if g > 0 else "below"),
                          icon='BLANK1')
        r = box.row(align=True)
        if rd and (rd.get('level') is False or (rd.get('ground_mm') is not None and abs(rd['ground_mm']) >= 2.0)):
            r.operator("birdaero.level_car", icon='ORIENTATION_GIMBAL')
        if emp is not None:
            r.operator("birdaero.unlevel_car", icon='LOOP_BACK')

    def _draw_check(L, context, st):
        row = L.row(align=True)
        row.operator("birdaero.check_model", icon='VIEWZOOM')
        row.prop(st, "check_before_run", text="", icon='AUTO')
        if not st.check_result:
            return
        try:
            d = json.loads(st.check_result)
        except ValueError:
            return
        tg = _targets(context)
        if not tg or d.get('case') != _case_name(tg, context.scene):
            return
        issues = d.get('issues') or []
        box = L.box()
        rd = d.get('ride') or {}
        _draw_ride(box, context, rd, tg)
        if not issues:
            box.label(text="Model check: no problems found", icon='CHECKMARK')
            return
        n = _chars(context, 80)
        for lev, txt, objs in issues[:6]:
            if txt.startswith("Ride"):
                continue  # shown above with its button
            lines = _wrap(txt, n)
            r = box.row(align=True)
            col = r.column(align=True)
            col.scale_y = 0.8
            for i, ln in enumerate(lines[:4]):
                col.label(text=ln, icon=('ERROR' if lev == 'ERROR' else 'INFO') if i == 0 else 'BLANK1')
            if objs:
                r.operator("birdaero.select_parts", text="", icon='RESTRICT_SELECT_OFF').names = json.dumps(objs[:200])

    class BIRDAERO_PT_insight(bpy.types.Panel):
        bl_space_type = 'VIEW_3D'
        bl_region_type = 'UI'
        bl_category = "BIRDaero"
        bl_label = "Where the Drag Comes From"
        bl_parent_id = "BIRDAERO_PT_main"

        @classmethod
        def poll(cls, context):
            st = context.scene.birdaero
            return st.engine == 'FLUIDX3D' and st.has_result

        def draw(self, context):
            st = context.scene.birdaero
            L = self.layout
            ins = _insight(st)
            if not ins:
                L.label(text="Run again with v0.8.0 to get the drag map and areas")
                return
            L.row().prop(st, "car_view", expand=True)
            row = L.row(align=True)
            row.prop(st, "show_curve", toggle=True, icon='GRAPH')
            row.prop(st, "show_spots", toggle=True, icon='LIGHT_SUN')
            if st.drift > 0.10:
                box = L.box()
                box.alert = True
                msg = ("The drag was still changing during averaging (%.0f%%): the result is not reliable."
                       % (100 * st.drift))
                where = _drift_where(ins)
                if where:
                    msg += " It changed most " + where + "."
                for ln in _wrap(msg, _chars(context, 70)):
                    box.label(text=ln, icon='ERROR' if ln == _wrap(msg, _chars(context, 70))[0] else 'BLANK1')
            zones = ins.get('zones', {})
            base = aero.fleet_baseline(_fleet_records(), st.quality, exclude_case=_shown_case(st))
            above = aero.outliers(zones, base)
            col = L.column(align=True)
            col.label(text="Drag by area (share · Cd):")
            for k in sorted(zones, key=lambda z: -zones[z]['share']):
                z = zones[k]
                sp = col.split(factor=0.5)
                sp.label(text=aero.ZONE_LABEL[k], icon='TRIA_UP' if k in above else 'BLANK1')
                sp.label(text="%d%%  ·  %.3f" % (round(z['share']), z['cd']))
            sub = col.row()
            sub.scale_y = 0.7
            if base:
                sub.label(text="\u25b2 clearly above the other cars at %s (%d)" % (st.quality.title(), base['n']))
            else:
                sub.label(text="Not enough runs at this quality to compare with")
            spots = ins.get('spots') or []
            if spots:
                L.label(text="Hot spots (numbered in the viewport):")
                c = L.column(align=True)
                for i, spt in enumerate(spots[:5]):
                    c.label(text="%d  %s · %d%% of the positive drag" % (i + 1, aero.ZONE_LABEL.get(spt['zone'], ''),
                                                                         round(spt['share'])))
            geom = ins.get('geom')  # not in the insight of runs restored from before v0.9.5: take it from the loaded result
            if not geom and LAST and (LAST.get('aero') or {}).get('geom') and LAST.get('meta', {}).get('case') == ins.get('case'):
                geom = LAST['aero']['geom']
            an = dict(zones=zones, spots=spots, dx=ins.get('dx', 0.0), geom=geom or {})
            sug = aero.suggestions(an, electric=ins.get('electric', True), base=base,
                                   cd=_calibrated_cd(st) if st.cal else None)
            n = _chars(context, 70)
            if base and sug and sug[0]['kind'] == 'hotspot':
                L.label(text="Suggestions:", icon='OUTLINER_OB_LIGHT')
                for ln in _wrap("No area stands out against the %d other cars at %s. The biggest hot spots are the best "
                                "places to start (lower confidence: the nose and the wake always cost drag)."
                                % (base['n'], st.quality.title()), n):
                    r = L.row()
                    r.scale_y = 0.7
                    r.label(text=ln)
            elif sug:
                L.label(text="Suggestions:", icon='OUTLINER_OB_LIGHT')
            for it in sug:
                box = L.box()
                col = box.column(align=True)
                if it['kind'] == 'outlier':
                    head = "%s  (%d%%, other cars %d%%)" % (it['label'], round(it['share']), round(it['ref']))
                elif it['kind'] == 'hotspot':
                    head = "%s  (hot spot %d%% of the positive drag)" % (it['label'], round(it['spot_share']))
                else:
                    head = it['label']
                col.label(text=head)
                col.scale_y = 0.8
                if it['counts'] and it['kind'] == 'outlier':
                    col.label(text="   about %d counts above the other cars" % max(1, round(it['counts'])))
                elif it['counts'] and it['kind'] == 'hotspot':
                    col.label(text="   about %d counts at this spot" % max(1, round(it['counts'])))
                if it['where']:
                    for ln in _wrap("Worst place: " + it['where'], n):
                        col.label(text="   " + ln)
                for h in it['hints']:
                    for j, ln in enumerate(_wrap(h, n)):
                        col.label(text=("\u2022 " if j == 0 else "   ") + ln)
            if sug:
                sub = L.row()
                sub.scale_y = 0.7
                sub.label(text="Ideas to try, not promised gains: check them with Variant Compare.")
            if _fleet_missing():
                L.operator("birdaero.fleet_data", icon='FILE_REFRESH')

    class BIRDAERO_PT_compare(bpy.types.Panel):
        bl_space_type = 'VIEW_3D'
        bl_region_type = 'UI'
        bl_category = "BIRDaero"
        bl_label = "Variant Compare"
        bl_parent_id = "BIRDAERO_PT_main"
        bl_options = {'DEFAULT_CLOSED'}

        def draw(self, context):
            st = context.scene.birdaero
            L = self.layout
            if st.engine != 'FLUIDX3D':
                L.label(text="Variant Compare needs the FluidX3D engine")
                return
            col = L.column(align=True)
            col.prop(st, "cmp_a", icon='OUTLINER_COLLECTION')
            col.prop(st, "cmp_b", icon='OUTLINER_COLLECTION')
            sub = L.column()
            sub.scale_y = 0.8
            for ln in _wrap("Put each design in its own collection at the same place. Both run on exactly the same grid, "
                            "so the difference is not blurred by voxel noise.", _chars(context, 70)):
                sub.label(text=ln)
            if CMP:
                L.label(text=st.cmp_state, icon='SORTTIME')
                L.operator("birdaero.compare_stop", icon='CANCEL')
            else:
                r = L.row()
                r.scale_y = 1.3
                r.operator("birdaero.compare", icon='ARROW_LEFTRIGHT')
                if st.cmp_state and st.cmp_state != 'done':
                    L.label(text=st.cmp_state, icon='INFO')
            d = _compare_data(st)
            if not d:
                return
            A, B = d['A'], d['B']
            box = L.box()
            col = box.column(align=True)

            def row(label, value, icon='NONE'):
                sp = col.split(factor=0.5)
                sp.label(text=label, icon=icon)
                sp.label(text=value)
            row("A  " + A['case'][:22], "Cd %.3f" % A['cal_cd'])
            row("B  " + B['case'][:22], "Cd %.3f" % B['cal_cd'])
            # the difference comes from the raw drag: the calibration that makes the absolute Cd right squeezes the
            # differences between shapes about 2x (DrivAerML variants; real EVs agree within their scatter)
            dcd = (B['cd'] - A['cd']) + (B.get('extra', 0.0) - A.get('extra', 0.0))
            unc = math.sqrt(A['se'] ** 2 + B['se'] ** 2)
            col.separator()
            if abs(dcd) <= max(2.0 * unc, 0.002):
                row("Difference", "%+.0f ± %.0f counts" % (dcd * 1000, 2 * unc * 1000), 'REMOVE')
                verdict = "No clear difference: within the uncertainty of the simulation."
            else:
                row("Difference", "%+.0f ± %.0f counts" % (dcd * 1000, 2 * unc * 1000),
                    'TRIA_DOWN' if dcd < 0 else 'TRIA_UP')
                verdict = "B has about %d counts %s drag than A (%.0f%%)." % (
                    round(abs(dcd) * 1000), "less" if dcd < 0 else "more", 100 * dcd / max(A['cal_cd'], 1e-6))
            for ln in _wrap(verdict, _chars(context, 70)):
                col.label(text=ln)
            dcda = (A['cal_cd'] + dcd) * B['area'] - A['cal_cd'] * A['area']
            f, kw, kwh = aero.energy(dcda, 1.0, 130.0)
            row("\u0394 Cd\u00b7A", "%+.3f m\u00b2" % dcda)
            row("At 130 km/h", "%+.2f kW · %+.2f kWh/100 km" % (kw, kwh))
            if max(A.get('drift', 0), B.get('drift', 0)) > 0.10:
                col.alert = True
                col.label(text="A run was not converged: repeat before deciding", icon='ERROR')
            za, zb = A.get('zones') or {}, B.get('zones') or {}
            if za and zb:
                col.separator()
                col.label(text="Where it changed (counts):")
                dz = {k: zb.get(k, 0) / max(B['cal'], 1e-6) - za.get(k, 0) / max(A['cal'], 1e-6) for k in aero.ZONES}
                for k in sorted(dz, key=lambda k: -abs(dz[k]))[:4]:
                    if abs(dz[k]) * 1000 >= 0.5:
                        row("  " + aero.ZONE_LABEL[k], "%+.0f" % (dz[k] * 1000))
            sub = box.row()
            sub.scale_y = 0.7
            sub.label(text="1 count = 0.001 Cd · ± is 2 standard errors · from the raw drag")

    class BIRDAERO_OT_clear_history(bpy.types.Operator):
        bl_idname = "birdaero.clear_history"
        bl_label = "Clear History"
        bl_description = "Forget the list of earlier runs (results on the objects stay)"

        def invoke(self, context, event):
            return context.window_manager.invoke_confirm(self, event)

        def execute(self, context):
            context.scene.birdaero.history = "[]"
            return {'FINISHED'}

    def _show_run(op, context, rid):
        if RUN:
            op.report({'WARNING'}, "A run is going on: wait until it has finished")
            return {'CANCELLED'}
        rec = _load_run(rid)
        if rec is None:
            op.report({'ERROR'}, "This run was not kept (runs from before v0.9.4 have only their numbers)")
            return {'CANCELLED'}
        objs = _show_case(context, rec.get('case', ''), rec.get('targets', []))
        _restore_run(context, rec)
        st = context.scene.birdaero
        msg = ""
        if LAST:
            try:
                build_outputs(context.scene, st)
            except Exception as e:
                msg = " (visuals: %s)" % e
        else:
            msg = " (its flow field file is missing: numbers only)"
        for win in context.window_manager.windows:
            for area in win.screen.areas:
                if area.type == 'VIEW_3D' and objs:
                    region = next((r for r in area.regions if r.type == 'WINDOW'), None)
                    try:
                        with context.temp_override(window=win, area=area, region=region):
                            bpy.ops.view3d.view_selected()
                    except Exception:
                        pass
                    break
        cd = _calibrated_cd(st) if st.cal else None
        op.report({'INFO'}, "%s, %s: Cd %s%s" % (rec.get('case', '?'), str(rec.get('quality', '')).title(),
                                                  ("%.3f" % cd) if cd is not None else "-", msg))
        _redraw_views()
        return {'FINISHED'}

    class BIRDAERO_OT_show_run(bpy.types.Operator):
        bl_idname = "birdaero.show_run"
        bl_label = "Show Run"
        bl_description = ("Show this run: its car (the other cars are hidden), its numbers in the Results panel and its "
                          "streamlines, slice and pressure / drag colours")
        run: StringProperty()

        def execute(self, context):
            return _show_run(self, context, self.run)

    class BIRDAERO_OT_step_run(bpy.types.Operator):
        bl_idname = "birdaero.step_run"
        bl_label = "Next Run"
        bl_description = "Show the previous or next kept run"
        step: IntProperty(default=1)

        def execute(self, context):
            st = context.scene.birdaero
            ids = [h.get('run') for h in _history_list(st) if h.get('run')]
            ids = [r for r in ids if os.path.exists(os.path.join(_runs_dir(), r + '.json'))]
            if not ids:
                self.report({'WARNING'}, "No kept runs yet")
                return {'CANCELLED'}
            i = ids.index(st.shown_run) + self.step if st.shown_run in ids else (len(ids) - 1)
            return _show_run(self, context, ids[i % len(ids)])

    class BIRDAERO_OT_fleet_data(bpy.types.Operator):
        bl_idname = "birdaero.fleet_data"
        bl_label = "Update Comparison Data"
        bl_description = ("Read the drag areas of the kept runs that were made before v0.9.5, so each car can be compared "
                          "with the other cars (takes a few seconds per run, once)")

        def execute(self, context):
            d = _runs_dir()
            todo = _fleet_missing()
            wm = context.window_manager
            wm.progress_begin(0, max(1, len(todo)))
            done = 0
            for i, fn in enumerate(todo):
                wm.progress_update(i)
                path = os.path.join(d, fn)
                try:
                    import pickle
                    with open(path, encoding='utf-8') as f:
                        rec = json.load(f)
                    with open(rec['pkl'], 'rb') as f:
                        data = pickle.load(f)
                    zs = _zone_shares(data.get('aero'))
                    del data
                    if not zs:
                        continue
                    rec['zones'] = zs
                    with open(path, 'w', encoding='utf-8') as f:
                        json.dump(rec, f, ensure_ascii=False, indent=1)
                    done += 1
                except Exception:
                    continue
            wm.progress_end()
            FLEET_CACHE.clear()
            self.report({'INFO'}, "%d run(s) updated" % done)
            _redraw_views()
            return {'FINISHED'}

    class BIRDAERO_OT_import_runs(bpy.types.Operator):
        bl_idname = "birdaero.import_runs"
        bl_label = "Find Kept Runs"
        bl_description = ("Add runs kept on this computer that are not listed yet (e.g. runs made in another file) "
                          "to the Results Library. Only runs whose car is in this file are added")
        def execute(self, context):
            st = context.scene.birdaero
            hist = _history_list(st)
            have = {h.get('run') for h in hist}
            d = _runs_dir()
            added = 0
            for fn in sorted(os.listdir(d)) if os.path.isdir(d) else []:
                if not fn.endswith('.json') or fn[:-5] in have:
                    continue
                try:
                    with open(os.path.join(d, fn), encoding='utf-8') as f:
                        rec = json.load(f)
                except Exception:
                    continue
                if rec.get('case') not in bpy.data.collections:
                    continue
                g = rec.get('settings') or {}
                hist.append(dict(run=rec['id'], case=rec['case'], engine=rec.get('engine', 'FLUIDX3D'),
                                 quality=rec.get('quality', ''), cd=g.get('cd', 0.0), se=g.get('se_cd', 0.0),
                                 cal=g.get('cal', 0.0), calv=g.get('cal_v', 0), cl=g.get('cl', 0.0),
                                 dcd=0.0 if g.get('electric_car', True) else 1.0,
                                 ctype='' if g.get('electric_car', True) else g.get('combustion_type', ''),
                                 area=g.get('area', 0.0), speed=g.get('speed', 0.0), status=g.get('status', ''),
                                 time=rec.get('time', '')))
                added += 1
                # the same run listed without its id (made by a version that did not keep runs): drop that line
                cd = round(g.get('cd', 0.0), 4)
                hist = [h for h in hist if h.get('run') or not (h.get('case') == rec['case'] and
                        str(h.get('quality', '')) == str(rec.get('quality', '')) and abs(h.get('cd', 0.0) - cd) < 6e-5)]
            hist.sort(key=lambda h: h.get('time', ''))
            st.history = json.dumps(hist[-200:])
            self.report({'INFO'}, "%d kept run(s) added" % added)
            _redraw_views()
            return {'FINISHED'}

    ZOOM_OLD_CAL = (0.646,)  # Fine Zoom factors of earlier versions, shown with the current factor

    def _zoom_cal(quality, cal):
        if quality == 'ZOOM' and any(abs(cal - c) < 5e-4 for c in ZOOM_OLD_CAL):
            return fx_backend.ZOOM_CALIBRATIONS.get('CAR', cal)
        return cal

    def _hist_cd_text(h):
        cd, cal = h.get('cd', 0.0), _zoom_cal(str(h.get('quality', '')), h.get('cal', 0.0))
        if h.get('engine') == 'OPENFOAM':
            return "%.3f" % cd
        dcd = (COMBUSTION_TYPES.get(h.get('ctype') or 'STANDARD', COMBUSTION_DCD) if h.get('dcd', 0.0) > 0 else 0.0)
        if not cal:
            return "- (%.3f)" % cd
        return "%.3f (%.3f)" % (cd * _car_cal(cal, h.get('calv', 0)) + dcd, cd)

    class BIRDAERO_PT_history(bpy.types.Panel):
        bl_space_type = 'VIEW_3D'
        bl_region_type = 'UI'
        bl_category = "BIRDaero"
        bl_label = "Results Library"
        bl_parent_id = "BIRDAERO_PT_main"
        bl_options = {'DEFAULT_CLOSED'}

        def draw(self, context):
            st = context.scene.birdaero
            L = self.layout
            hist = _history_list(st)
            row = L.row(align=True)
            row.operator("birdaero.step_run", text="", icon='TRIA_LEFT').step = -1
            cur = next((h for h in hist if h.get('run') and h.get('run') == st.shown_run), None)
            row.label(text=("%s · %s" % (cur.get('case', '?')[:22], str(cur.get('quality', '')).title()))
                      if cur else "Click a run to show it")
            row.operator("birdaero.step_run", text="", icon='TRIA_RIGHT').step = 1
            if not hist:
                L.label(text="Finished runs are listed here")
                L.operator("birdaero.import_runs", icon='FILE_REFRESH')
                return
            col = L.column(align=True)
            hdr = col.split(factor=0.48)
            hdr.label(text="Car")
            r = hdr.split(factor=0.36)
            r.label(text="Quality")
            r.label(text="Cd cal. (raw)")
            for h in reversed(hist[-40:]):
                rid = h.get('run', '')
                row = col.split(factor=0.48, align=True)
                if rid:
                    op = row.operator("birdaero.show_run", text=h.get('case', '?')[:22],
                                      icon='RADIOBUT_ON' if rid == st.shown_run else 'RESTRICT_VIEW_OFF',
                                      depress=(rid == st.shown_run))
                    op.run = rid
                else:
                    row.label(text=h.get('case', '?')[:22], icon='BLANK1')
                r = row.split(factor=0.36)
                q = str(h.get('quality', '')).title()
                if h.get('engine') == 'OPENFOAM':
                    q = "OF " + {'Standard': 'Std'}.get(q, q)
                r.label(text=q[:8])
                r.label(text=_hist_cd_text(h))
            if len(hist) > 40:
                L.label(text="%d older runs not listed" % (len(hist) - 40))
            if any(h.get('engine') == 'OPENFOAM' for h in hist[-40:]):
                L.label(text="OF = OpenFOAM: Cd needs no calibration")
            row = L.row(align=True)
            row.operator("birdaero.import_runs", icon='FILE_REFRESH')
            row.operator("birdaero.clear_history", text="Clear List", icon='TRASH')

    class BIRDAERO_PT_visuals(bpy.types.Panel):
        bl_space_type = 'VIEW_3D'
        bl_region_type = 'UI'
        bl_category = "BIRDaero"
        bl_label = "Visuals"
        bl_parent_id = "BIRDAERO_PT_main"
        bl_options = {'DEFAULT_CLOSED'}

        def draw(self, context):
            st = context.scene.birdaero
            L = self.layout
            L.prop(st, "make_lines")
            sub = L.column(align=True)
            sub.active = st.make_lines
            row = sub.row(align=True)
            row.prop(st, "lines_y")
            row.prop(st, "lines_z")
            sub.prop(st, "line_radius")
            L.prop(st, "make_pressure")
            sub = L.column(align=True)
            sub.active = st.make_pressure
            sub.prop(st, "pressure_material")
            row = sub.row(align=True)
            row.prop(st, "cp_min")
            row.prop(st, "cp_max")
            row = sub.row(align=True)
            row.operator("birdaero.pressure_view", text="Pressure", icon='SHADING_RENDERED').mode = 'PRESSURE'
            row.operator("birdaero.pressure_view", text="Original Materials", icon='MATERIAL').mode = 'ORIGINAL'
            sub.prop(st, "show_colorbar")
            L.prop(st, "make_slice")
            sub = L.column(align=True)
            sub.active = st.make_slice
            sub.row().prop(st, "slice_axis", expand=True)
            sub.prop(st, "slice_mode")
            sub.prop(st, "slice_pos", slider=True)
            col = L.column(align=True)
            col.label(text="Add planes by clicking on the model:")
            row = col.row(align=True)
            picking = _picker_axis()
            for lab, ax in (("Y plane", 'FRONT'), ("Z plane", 'TOP'), ("X plane", 'SIDE')):
                row.operator("birdaero.add_plane", text=lab, icon='EYEDROPPER', depress=(picking == ax)).axis = ax
            if picking:
                col.label(text="Picking: click on the model · Esc ends", icon='INFO')
            row.operator("birdaero.remove_planes", text="", icon='TRASH')
            planes = sorted(_plane_objects(), key=lambda o: o.name)
            if planes:
                col.prop(st, "show_planes", text="Planes (%d)" % len(planes))
                box = col.box()
                box.active = st.show_planes
                lst = box.column(align=True)
                for o in planes:
                    r = lst.row(align=True)
                    r.label(text=_plane_short(o.name), icon='MESH_PLANE')
                    r.prop(o, "hide_viewport", text="", emboss=False)
                    r.prop(o, "hide_render", text="", emboss=False)
                    r.operator("birdaero.remove_plane", text="", icon='X', emboss=False).name = o.name
            L.prop(st, "show_tunnel")
            row = L.row(align=True)
            row.operator("birdaero.update_visuals", icon='FILE_REFRESH')
            row.operator("birdaero.clear", icon='TRASH', text="")

    def _sig_k(v):
        return ('%.1f M' % (v / 1e6)) if v >= 1e6 else ('%d k' % round(v / 1e3)) if v >= 1e3 else '%d' % round(v)

    def _chars(context, inset=60):
        """Characters that fit on one label line in the current sidebar (box padding included)."""
        try:
            scale = context.preferences.system.ui_scale or 1.0
            width = context.region.width
        except AttributeError:
            return 46
        return max(18, int((width - inset * scale) / (6.0 * scale)))

    def _wrap(text, n):
        out, line = [], ''
        for w in text.split():
            if len(line) + len(w) + 1 > n:
                out.append(line)
                line = w
            else:
                line = (line + ' ' + w).strip()
        if line:
            out.append(line)
        return out

    @bpy.app.handlers.persistent
    def _on_load(_):
        _abort_run(kill=True)
        LAST.clear()
        PICKER.clear()

    # ------------------------------------------------------------------ files from "Slipstream Aero" / "BIRD" (< v0.7.0)
    LEGACY_BLOCK = re.compile(r'^Slipstream (Tunnel|Streamlines|Slice|Wheels|Plane|Pressure|Tubes)\b')
    LEGACY_COLL = re.compile(r'^Slipstream( \(.*\))?$')
    LEGACY_ATTRS = (('slipstream_cp_valid', 'birdaero_cp_valid'), ('slipstream_cp', 'birdaero_cp'),
                    ('slipstream_value', 'birdaero_value'), ('Slipstream Cp', 'BIRDaero Cp'))
    LEGACY_NODE_ATTRS = dict(LEGACY_ATTRS + (('Slipstream', 'BIRDaero'),))

    def _copy_legacy_settings(old, st):
        """Copy stored values of the old 'slipstream' settings group into the BIRDaero settings through RNA, so menu
        values (stored as numbers) and switches come out right. Unknown or removed settings are skipped."""
        n = 0
        props = st.bl_rna.properties
        for k in old.keys():
            p = props.get(k)
            if p is None or p.is_readonly or k == 'rna_type':
                continue
            v = old[k]
            try:
                if p.type == 'ENUM':
                    ident = next((it.identifier for it in p.enum_items if it.value == v), None) if isinstance(v, int) else v
                    if ident is None:
                        continue
                    setattr(st, k, ident)
                elif p.type == 'BOOLEAN':
                    setattr(st, k, bool(v))
                elif p.type in ('INT', 'FLOAT') and getattr(p, 'array_length', 0):
                    setattr(st, k, list(v))
                else:
                    setattr(st, k, v)
                n += 1
            except Exception:
                pass
        return n

    def _migrate_legacy():
        """Bring scenes made by Slipstream Aero / BIRD (before v0.7.0) to the BIRDaero names: scene settings and
        results, result objects, collections, materials, node groups, mesh attributes and the saved-material marks.
        Only the add-on's own data-blocks are renamed. Safe to call again. Returns the number of changes."""
        n = 0
        for sc in bpy.data.scenes:
            if sc.library is not None:
                continue
            store = sc.bl_system_properties_get() if hasattr(sc, 'bl_system_properties_get') else sc
            old = store.get('slipstream') if store is not None else None
            if old is not None and hasattr(old, 'keys'):
                n += _copy_legacy_settings(old, sc.birdaero)
                try:
                    del store['slipstream']
                except Exception:
                    pass
            st = sc.birdaero
            for key in ('result_file', 'case_dir'):
                val = getattr(st, key, '')
                if val and ('SlipstreamAero' in val or 'slipstream_case' in val):
                    cand = val.replace('SlipstreamAero', 'BIRDaero').replace('slipstream_case', 'birdaero_case')
                    if os.path.exists(cand) or not os.path.exists(val):
                        setattr(st, key, cand)
                        n += 1
        for coll, rx in ((bpy.data.collections, LEGACY_COLL), (bpy.data.objects, LEGACY_BLOCK), (bpy.data.meshes, LEGACY_BLOCK),
                         (bpy.data.materials, LEGACY_BLOCK), (bpy.data.node_groups, LEGACY_BLOCK), (bpy.data.curves, LEGACY_BLOCK)):
            for idb in list(coll):
                if idb.library is None and rx.match(idb.name):
                    new = 'BIRDaero' + idb.name[len('Slipstream'):]
                    if coll.get(new) is None:
                        idb.name = new
                        n += 1
        for me in bpy.data.meshes:
            if me.library is not None:
                continue
            pairs = LEGACY_ATTRS + ((('Slipstream', 'BIRDaero'),) if me.name.startswith('BIRDaero ') else ())
            for a_old, a_new in pairs:
                a = me.attributes.get(a_old)
                if a is not None and me.attributes.get(a_new) is None:
                    a.name = a_new
                    n += 1
        for ob in bpy.data.objects:
            if ob.library is None and 'slipstream_materials' in ob and 'birdaero_materials' not in ob:
                ob['birdaero_materials'] = ob['slipstream_materials']
                del ob['slipstream_materials']
                n += 1
        for mat in bpy.data.materials:
            if mat.library is not None or not mat.name.startswith('BIRDaero ') or not mat.node_tree:
                continue
            for node in mat.node_tree.nodes:
                if node.bl_idname == 'ShaderNodeAttribute' and node.attribute_name in LEGACY_NODE_ATTRS:
                    node.attribute_name = LEGACY_NODE_ATTRS[node.attribute_name]
                    n += 1
                elif node.bl_idname == 'ShaderNodeVertexColor' and node.layer_name in LEGACY_NODE_ATTRS:
                    node.layer_name = LEGACY_NODE_ATTRS[node.layer_name]
                    n += 1
        return n

    @bpy.app.handlers.persistent
    def _on_load_post(_):
        _index_reset()
        try:
            _migrate_legacy()
        except Exception:
            import traceback
            traceback.print_exc()

    def _migrate_soon():
        _on_load_post(None)
        return None

    CLASSES = (BirdaeroPreferences, BirdaeroSettings, BIRDAERO_OT_run, BIRDAERO_OT_check_openfoam, BIRDAERO_OT_stop, BIRDAERO_OT_update, BIRDAERO_OT_clear, BIRDAERO_OT_add_plane, BIRDAERO_OT_remove_planes, BIRDAERO_OT_remove_plane, BIRDAERO_OT_pressure_view, BIRDAERO_OT_reset, BIRDAERO_OT_clear_history, BIRDAERO_OT_show_run, BIRDAERO_OT_step_run, BIRDAERO_OT_import_runs, BIRDAERO_OT_fleet_data, BIRDAERO_OT_measure_length,
               BIRDAERO_OT_check_model, BIRDAERO_OT_forget_device, BIRDAERO_OT_level_car, BIRDAERO_OT_unlevel_car, BIRDAERO_OT_select_parts, BIRDAERO_OT_compare, BIRDAERO_OT_compare_stop,
               BIRDAERO_PT_main, BIRDAERO_PT_results, BIRDAERO_PT_insight, BIRDAERO_PT_compare, BIRDAERO_PT_history,
               BIRDAERO_PT_visuals)

    def register():
        for c in CLASSES:
            bpy.utils.register_class(c)
        bpy.types.Scene.birdaero = PointerProperty(type=BirdaeroSettings)
        bpy.app.handlers.load_pre.append(_on_load)
        bpy.app.handlers.load_post.append(_on_load_post)
        bpy.app.timers.register(_migrate_soon, first_interval=0.5)  # the file that is open while the add-on is enabled
        BAR_HANDLE.append(bpy.types.SpaceView3D.draw_handler_add(_draw_colorbar, (), 'WINDOW', 'POST_PIXEL'))
        INSIGHT_HANDLE.append(bpy.types.SpaceView3D.draw_handler_add(_draw_insight, (), 'WINDOW', 'POST_PIXEL'))

    def unregister():
        _abort_run(kill=True)
        if bpy.app.timers.is_registered(_poll_timer):
            bpy.app.timers.unregister(_poll_timer)
        while BAR_HANDLE:
            try:
                bpy.types.SpaceView3D.draw_handler_remove(BAR_HANDLE.pop(), 'WINDOW')
            except Exception:
                pass
        while INSIGHT_HANDLE:
            try:
                bpy.types.SpaceView3D.draw_handler_remove(INSIGHT_HANDLE.pop(), 'WINDOW')
            except Exception:
                pass
        CMP.clear()
        if bpy.app.timers.is_registered(_compare_timer):
            bpy.app.timers.unregister(_compare_timer)
        if _on_load in bpy.app.handlers.load_pre:
            bpy.app.handlers.load_pre.remove(_on_load)
        if _on_load_post in bpy.app.handlers.load_post:
            bpy.app.handlers.load_post.remove(_on_load_post)
        if bpy.app.timers.is_registered(_migrate_soon):
            bpy.app.timers.unregister(_migrate_soon)
        del bpy.types.Scene.birdaero
        for c in reversed(CLASSES):
            bpy.utils.unregister_class(c)
