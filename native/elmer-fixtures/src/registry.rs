//! Case-qualified fixture selection.
//!
//! Test plugins are named by file, not by purpose: `Source` is the 1dtests
//! right-hand side, a manufactured source in `BDM2D` and `MixedPoisson*`, and
//! more, each with different arguments. A fixture is therefore keyed by
//! `(case, library, entry)` where `case` is the `fem/tests/<dir>` name, and
//! the caller picks the case it is running. Nothing is registered process-wide
//! on its own.
//!
//! Each call builds new fixture state, so two simulations (or two cases in
//! one test process) never share `SAVE`d Fortran variables.
//!
//! Scalar functions go into an [`UdfRegistry`] ([`install`], or
//! [`install_live`] for a [`Simulation`]); solver procedures and element
//! assembly routines into a [`SolverRegistry`] ([`register`]). A composition
//! running case `case` calls both, and [`init_sections`], before
//! `Simulation::setup`.

use std::sync::Arc;

use elmer_core::{ElemId, MeshView, ParamMap, Params};
use elmer_expr::{MatcEngine, Udf, UdfRegistry};
use elmer_solver::solver::procedure_of;
use elmer_solver::{ElementAssembly, Model, Simulation, SolverFactory, SolverRegistry};

use crate::adv_react_dg_p;
use crate::blowers;
use crate::catenary;
use crate::sphere_bottom;
use crate::time_integrate;
use crate::travelling_heater as heater;
use crate::benchmark_shell;
use crate::block_lin_elast;
use crate::bentonite;
use crate::edge_element_test;
use crate::edge_element_solve;
use crate::edge_fe_interpolation;
use crate::hooks::{BlockPoissonBulk, PoissonBoundary, PoissonBulk};
use crate::hrot;
use crate::levelset;
use crate::l2nd_derivatives;
use crate::model_pde_handle;
use crate::model_pde_splitted;
use crate::poisson_ml;
use crate::poisson_solver;
use crate::compute_error;
use crate::face_fe_interpolation;
use crate::count_solver;
use crate::linear_forms_assembly;
use crate::calculate_fraction;
use crate::cylinder_normal;
use crate::difference;
use crate::keyword_compare;
use crate::sun_angle;
use crate::mesh_colour;
use crate::curved_bndry_pfem;
use crate::single_edge_elements;
use crate::single_elements;
use crate::q1q0;
use crate::stokes_pfem;
use crate::stokes_proj;
use crate::tresca;
use crate::udf::{init_dist_fn, mixed_source_2d_fn, mixed_source_3d_fn, my_source_fn, stdout_sink, AlternatingSource, OneDSource, OneDTolerances};
use crate::ModelView;

type Build = fn(Arc<dyn ModelView>) -> Udf;

/// The `fem/tests` directory of a ctest name: `ADD_ELMER_TEST(name NPROCS 1
/// 3)` runs one directory as `name` and `name_np3`, so the `_np<N>` suffix
/// is dropped.
fn source_case(case: &str) -> &str {
    match case.rsplit_once("_np") {
        Some((base, n)) if !base.is_empty() && !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()) => base,
        _ => case,
    }
}

/// `(case, library, entry, builder)`. Library and entry are the strings the
/// case's `Procedure` keyword uses.
const FIXTURES: &[(&str, &str, &str, Build)] = &[
    // `CurvedBndryPFEM2/Poisson.f90`'s `CircX` / `CircY`: the displacement
    // that takes a point radially onto the circle of radius sqrt(2).
    ("CurvedBndryPFEM2", "./Poisson", "CircX", |_| Udf::Const(Arc::new(curved_bndry_pfem::circ_x))),
    ("CurvedBndryPFEM2", "./Poisson", "CircY", |_| Udf::Const(Arc::new(curved_bndry_pfem::circ_y))),
    ("SD_CurvedBndryPFEM2", "./Poisson", "CircX", |_| Udf::Const(Arc::new(curved_bndry_pfem::circ_x))),
    ("SD_CurvedBndryPFEM2", "./Poisson", "CircY", |_| Udf::Const(Arc::new(curved_bndry_pfem::circ_y))),
    ("ConstantParamFunc", "MySource", "MySource", |_| Udf::Node(my_source_fn())),
    // `OptimizeSimplexFourHeaters/CostFunction.f90`: the FindOptimum cost.
    ("OptimizeSimplexFourHeaters", "CostFunction", "CostFunction", |m| {
        Udf::Node(crate::four_heaters::CostFunction::new(m).into_fn())
    }),
    // `OptimizeSimplexFourHeatersInt/CostFunction.f90`: the Run Control cost.
    ("OptimizeSimplexFourHeatersInt", "CostFunction", "CostFunction", |m| {
        Udf::Node(crate::four_heaters::CostFunction::new(m).into_fn())
    }),
    ("1sttime", "Source", "Source", |m| Udf::Node(time_integrate::Source::new(m, time_integrate::Order::First).into_fn())),
    ("2ndtime", "Source", "Source", |m| Udf::Node(time_integrate::Source::new(m, time_integrate::Order::Second).into_fn())),
    // `KeywordCompare2/RealFunctionTests.F90` and `KeywordCompare3/
    // RealVecFunctionTests.F90`: `FunA = t`, `FunB` the node's `x + y`,
    // `FunC` of the coordinates, `x**4 + y**4` and `x**2 + y**2`.
    ("KeywordCompare2", "RealFunctionTests", "FunA", |_| Udf::Node(Arc::new(|_, t| t[0]))),
    ("KeywordCompare2", "RealFunctionTests", "FunB", |m| Udf::Node(keyword_compare::node_x_plus_y(m))),
    ("KeywordCompare2", "RealFunctionTests", "FunC", |_| Udf::Node(Arc::new(|_, x| x[0].powi(4) + x[1].powi(4)))),
    ("KeywordCompare3", "RealVecFunctionTests", "FunA", |_| Udf::Node(Arc::new(|_, t| t[0]))),
    ("KeywordCompare3", "RealVecFunctionTests", "FunB", |m| Udf::Node(keyword_compare::node_x_plus_y(m))),
    ("KeywordCompare3", "RealVecFunctionTests", "FunC", |_| Udf::Node(Arc::new(|_, x| x[0].powi(2) + x[1].powi(2)))),
    ("AdvDiffFCT", "InitDist", "InitDist", |m| Udf::Node(init_dist_fn(m))),
    // `levelset1/InitSquare.f90` and `LevelsetFallingDrop/DropStuff.F90`'s
    // initial level-set functions; `FrameVelo` reads and adds `res:`
    // results through the live model.
    ("levelset1", "InitSquare", "InitSquare", |m| Udf::Node(levelset::init_square_fn(m))),
    ("LevelsetFallingDrop", "DropStuff", "InitCircle", |m| Udf::Node(levelset::init_circle_fn(m))),
    ("LevelsetFallingDrop", "DropStuff", "FrameVelo", |m| Udf::Node(levelset::frame_velo_fn(m))),
    // `Source.F90` of the 2D mixed Poisson tests: zero, and the source of
    // the manufactured `u = 16 (x - x^2)(y - y^2)`.
    ("MixedPoisson2D", "Source", "SourceFun", |_| Udf::Node(Arc::new(|_, _| 0.0))),
    ("RaviartThomas2D", "Source", "SourceFun", |m| Udf::Node(mixed_source_2d_fn(m))),
    ("BDM2D", "Source", "SourceFun", |m| Udf::Node(mixed_source_2d_fn(m))),
    ("NormalTangentialDisplacement", "TangentForce", "TangentForce", |m| {
        Udf::Node(crate::tangent_force::tangent_force_fn(m))
    }),
    // The 3D ones: zero, and the source of `u = -64 (x^2 - 1/4)(y^2 -
    // 1/4)(z^2 - 1/4)`.
    ("MixedPoisson3D", "Source", "SourceFun", |_| Udf::Node(Arc::new(|_, _| 0.0))),
    ("MixedPoisson3D_Brick", "Source", "SourceFun", |_| Udf::Node(Arc::new(|_, _| 0.0))),
    ("RaviartThomas3D", "Source", "SourceFun", |m| Udf::Node(mixed_source_3d_fn(m))),
    // BDM3D compiles the same `Source.F90` as RaviartThomas3D.
    ("BDM3D", "Source", "SourceFun", |m| Udf::Node(mixed_source_3d_fn(m))),
    ("1dtests", "Source", "Source", |m| {
        Udf::Node(OneDSource::new(m, OneDTolerances::ONE_D_TESTS).into_fn())
    }),
    ("1dtests_MeshLevels", "Source", "Source", |m| {
        Udf::Node(OneDSource::new(m, OneDTolerances::MESH_LEVELS).into_fn())
    }),
    ("MeshSolverCubeToSphere", "SphereDistance", "SphereDistance", |m| Udf::Node(crate::udf::sphere_distance_fn(m))),
    // `FsiStuff.f90`: the beam's Young's modulus and the ramped inflow.
    ("fsi_beam", "FsiStuff", "Youngs", |m| Udf::Node(crate::udf::fsi_youngs_fn(m))),
    ("fsi_beam", "FsiStuff", "Inflow", |m| Udf::Node(crate::udf::fsi_inflow_fn(m))),
    ("fsi_beam_nodalforce", "FsiStuff", "Youngs", |m| Udf::Node(crate::udf::fsi_youngs_fn(m))),
    ("fsi_beam_nodalforce", "FsiStuff", "Inflow", |m| Udf::Node(crate::udf::fsi_inflow_fn(m))),
    // `Motion.f90`: the pump's displacement, of its argument (`Time`).
    ("ArteryOutlet", "./Motion", "Motion", |_| {
        Udf::Node(Arc::new(|_, t| crate::udf::artery_motion(t.first().copied().unwrap_or(0.0))))
    }),
    // Its argument `cpar` exists only through `Apply Explicit Control`,
    // which `elmer-run` refuses by name until it is implemented; with it
    // missing, `elmer-expr` would evaluate the argument as zero.
    // Serial: rank 0 prints.
    ("HeatControlExplicit", "AlternatingSource", "AlternatingSource", |_| {
        Udf::Node(AlternatingSource::new(true, stdout_sink()).into_fn())
    }),
    // `mhd/exmag.f90`: the applied vertical field `B0 sin(w t)` and
    // `-dB/dt = -B0 w cos(w t)` (`B0 = 1e-4`, `f = 3`, `w = 2 PI f`) of
    // their argument (`Time`).
    ("mhd", "exmag", "appliedB", |_| {
        Udf::Node(Arc::new(|_, t| {
            let (b0, f) = (0.0001_f64, 3.0_f64);
            b0 * (2.0 * std::f64::consts::PI * f * t[0]).sin()
        }))
    }),
    ("mhd", "exmag", "applieddBdt", |_| {
        Udf::Node(Arc::new(|_, t| {
            let (b0, f) = (0.0001_f64, 3.0_f64);
            let w = 2.0 * std::f64::consts::PI * f;
            -(b0 * w * (w * t[0]).cos())
        }))
    }),
    // `mgdyn_anisotropic_rel/reluctivity.F90` and `mgdyn_anisotropic_rel2/
    // reluctivity.F90`: the 3x3 reluctivity of the coordinates.
    ("mgdyn_anisotropic_rel", "reluctivity", "reluct", |_| crate::reluctivity::reluct()),
    ("mgdyn_anisotropic_rel2", "reluctivity", "reluctfun", |_| crate::reluctivity::reluctfun_coord()),
    // `mgdyn_anisotropic_cond/currents.f90` (50 Hz) and
    // `mgdyn_lamstack_lowfreq_transient/currents.f90` (500 Hz): the coil's
    // source current density of the coordinates and time.
    ("mgdyn_anisotropic_cond", "currents", "currdens1", |_| crate::currents::currdens(50.0, crate::currents::Component::X)),
    ("mgdyn_anisotropic_cond", "currents", "currdens2", |_| crate::currents::currdens(50.0, crate::currents::Component::Y)),
    ("mgdyn_anisotropic_cond", "currents", "currdens3", |_| crate::currents::currdens(50.0, crate::currents::Component::Z)),
    ("mgdyn_lamstack_lowfreq_transient", "currents", "currdens1", |_| crate::currents::currdens(500.0, crate::currents::Component::X)),
    ("mgdyn_lamstack_lowfreq_transient", "currents", "currdens2", |_| crate::currents::currdens(500.0, crate::currents::Component::Y)),
    ("mgdyn_lamstack_lowfreq_transient", "currents", "currdens3", |_| crate::currents::currdens(500.0, crate::currents::Component::Z)),
    // `HydrostaticNSVec-ISMIP-HOM-C/ismip_c.F90`: the shallow-ice initial
    // velocity and pressure and the basal sliding coefficient.
    ("HydrostaticNSVec-ISMIP-HOM-C", "ismip_c", "uSIAB", |m| Udf::Node(crate::ismip_c::u_siab_fn(m))),
    ("HydrostaticNSVec-ISMIP-HOM-C", "ismip_c", "wSIAB", |m| Udf::Node(crate::ismip_c::w_siab_fn(m))),
    ("HydrostaticNSVec-ISMIP-HOM-C", "ismip_c", "pSIAB", |m| Udf::Node(crate::ismip_c::p_siab_fn(m))),
    ("HydrostaticNSVec-ISMIP-HOM-C", "ismip_c", "Sliding", |m| Udf::Node(crate::ismip_c::sliding_fn(m, stdout_sink()))),
    // `mhd/exmag.f90`: the applied vertical field `B0 sin(w t)` and
    // `-dB/dt = -B0 w cos(w t)` (`B0 = 1e-4`, `f = 3`, `w = 2 PI f`) of
    // their argument (`Time`).
    ("mhd", "exmag", "appliedB", |_| {
        Udf::Node(Arc::new(|_, t| {
            let (b0, f) = (0.0001_f64, 3.0_f64);
            b0 * (2.0 * std::f64::consts::PI * f * t[0]).sin()
        }))
    }),
    ("mhd", "exmag", "applieddBdt", |_| {
        Udf::Node(Arc::new(|_, t| {
            let (b0, f) = (0.0001_f64, 3.0_f64);
            let w = 2.0 * std::f64::consts::PI * f;
            -(b0 * w * (w * t[0]).cos())
        }))
    }),
    // `HeatAnisoUDF/HeatCondAniso.F90`: the 2x2 conductivity
    // `diag(1 + t/5, 20 - 2 t)` of its argument (`Coordinate 1`).
    ("HeatAnisoUDF", "HeatCondAniso", "HeatCondAniso", |_| {
        Udf::Array(Arc::new(|_, args, f| {
            let t = args.first().copied().unwrap_or(0.0);
            f.copy_from_slice(&[1.0 + t / 5.0, 0.0, 0.0, 20.0 - 2.0 * t]);
        }))
    }),
];

/// `GetCReal(Model % Simulation, key)` before the run: `None` when the
/// keyword is missing.
type SimReal<'a> = dyn FnMut(&str) -> Result<Option<f64>, String> + 'a;

/// Fixtures that also read the Simulation section (`GetCReal(Model %
/// Simulation, ...)`): `(case, library, entry, builder)`, the builder given
/// the section's reals.
type SimBuild = fn(Arc<dyn ModelView>, &mut SimReal<'_>) -> Udf;

const SIM_FIXTURES: &[(&str, &str, &str, SimBuild)] = &[
    ("bodydir2", "Blowers", "BlowerVelox", |m, r| Udf::Node(blowers::function(m, Arc::new(blowers::read(r)), blowers::What::Vx))),
    ("bodydir2", "Blowers", "BlowerVeloy", |m, r| Udf::Node(blowers::function(m, Arc::new(blowers::read(r)), blowers::What::Vy))),
    ("bodydir2", "Blowers", "BlowerVeloCond", |m, r| {
        Udf::Node(blowers::function(m, Arc::new(blowers::read(r)), blowers::What::Cond))
    }),
    ("TravellingHeater", "HeatSource", "TravellingHeatSource", |m, r| {
        Udf::Node(heater::function(m, Arc::new(heater::read(r)), heater::What::Travelling))
    }),
    ("TravellingHeater2", "HeatSource", "FixedHeatSource", |m, r| {
        Udf::Node(heater::function(m, Arc::new(heater::read(r)), heater::What::Fixed))
    }),
    ("TravellingHeater2", "HeatSource", "TravellingSlabVelo", |m, r| {
        Udf::Node(heater::function(m, Arc::new(heater::read(r)), heater::What::SlabVelo))
    }),
    ("LimitDisplacement2", "ContactBC", "SphereBottom", |m, r| {
        Udf::Node(sphere_bottom::function(m, Arc::new(sphere_bottom::read(r))))
    }),
    ("RigidMeshMapperCatenary", "CatenaryCurve", "CatenaryCurve", |m, r| {
        Udf::Node(catenary::function(m, Arc::new(catenary::read(r))))
    }),
    // `ModelPDEipadapt/Capacity.F90`: `ListGetConstReal(Simulation,
    // 'Bandwidth Parameter')`.
    ("ModelPDEipadapt", "Capacity", "Capacity", |_, r| {
        let width = r("bandwidth parameter").ok().flatten().unwrap_or(0.0);
        Udf::Node(crate::udf::capacity_fn(width, stdout_sink()))
    }),
    // `ParticleAdvectorZalesak/Zalesak.f90`: `Zalesak Lx` / `Zalesak Ly`.
    ("ParticleAdvectorZalesak", "Zalesak", "InitZalesak", |m, r| {
        let size = Arc::new(levelset::zalesak_size(&*m, r));
        Udf::Node(levelset::init_zalesak_fn(m, size))
    }),
    ("ParticleAdvectorZalesak", "Zalesak", "RotateVeloX", |m, r| {
        let size = Arc::new(levelset::zalesak_size(&*m, r));
        Udf::Node(levelset::rotate_velo_fn(m, size, true))
    }),
    ("ParticleAdvectorZalesak", "Zalesak", "RotateVeloY", |m, r| {
        let size = Arc::new(levelset::zalesak_size(&*m, r));
        Udf::Node(levelset::rotate_velo_fn(m, size, false))
    }),
];

/// Fixtures that read the Simulation section's other keywords at their
/// first call (`ListGetLogical(Model % Simulation, ...)`): `(case,
/// library, entry, builder)`, the builder given the section.
type SectionBuild = fn(Arc<dyn ModelView>, &ParamMap) -> Udf;

const SECTION_FIXTURES: &[(&str, &str, &str, SectionBuild)] = &[
    ("fsi_beam_optimize", "WallProfiles", "LeftWall", |m, s| {
        Udf::Node(crate::udf::wall_profile_fn(m, s.logical("fixed area") == Some(true), true))
    }),
    ("fsi_beam_optimize", "WallProfiles", "RightWall", |m, s| {
        Udf::Node(crate::udf::wall_profile_fn(m, s.logical("fixed area") == Some(true), false))
    }),
];

/// Fixtures that read the model's sections through `Model %
/// CurrentElement` (its body's material): `(case, library, entry,
/// builder)`, the builder given the live model, the simulation and its mesh.
type ModelBuild = fn(Arc<dyn ModelView>, &Simulation, &dyn MeshView) -> Udf;

const MODEL_FIXTURES: &[(&str, &str, &str, ModelBuild)] = &[
    // `levelset2/MyStuff.f90` and `LevelsetFallingDrop/DropStuff.F90`: the
    // same `Viscosity`.
    ("levelset2", "MyStuff", "Viscosity", |_, s, m| viscosity_fixture(s, m)),
    ("LevelsetFallingDrop", "DropStuff", "Viscosity", |_, s, m| viscosity_fixture(s, m)),
    // `mgdyn_bh_relfun/reluctivity.F90`: the reluctivity of its material's
    // `my h-b curve`, stored in the IP variable `nu`.
    ("mgdyn_bh_relfun", "reluctivity", "reluctfun", crate::reluctivity::reluctfun_hb),
    // `CompressIdealGas2/DensityFun.F90`: the ideal gas density and its
    // pressure derivative, with the material's reference state.
    ("CompressIdealGas2", "DensityFun", "GasDensity", |_, s, m| crate::density_fun::gas_density(s, m)),
    ("CompressIdealGas2", "DensityFun", "GasDrhodp", |_, s, m| crate::density_fun::gas_drhodp(s, m)),
    // `Zirka/udfs.F90`: the boundary potential `x * a_mult(time)`.
    ("Zirka", "udfs", "a", |v, s, m| crate::zirka_udfs::a(s, m, v)),
    // `mgdyn2D_bh_relfun/reluctivity.F90`: the 2x2 one, `diag(nu, 1.5 nu)`.
    ("mgdyn2D_bh_relfun", "reluctivity", "reluctfun", crate::reluctivity::reluctfun_hb_2d),
];

/// The level-set `Viscosity`: each material's `Inside Viscosity`, `Outside
/// Viscosity` and `Levelset Bandwidth` (`ListGetConstReal`, 0 when
/// missing) and the material of each element's body.
fn viscosity_fixture(sim: &Simulation, mesh: &dyn MeshView) -> Udf {
    let model = &sim.model;
    let materials = model
        .materials
        .iter()
        .map(|m| {
            Some(levelset::Step {
                inside: m.real("inside viscosity").unwrap_or(0.0),
                outside: m.real("outside viscosity").unwrap_or(0.0),
                bandwidth: m.real("levelset bandwidth").unwrap_or(0.0),
            })
        })
        .collect();
    let nb = mesh.n_bulk();
    let element_material = (0..nb + mesh.n_boundary())
        .map(|t| {
            let tag = mesh.element(ElemId(t as u32)).tag;
            let body = if t < nb { model.body_of_tag(tag)? } else { model.boundary_body(tag)? };
            let mat = model.bodies.get(body - 1)?.integer("material")?;
            (mat >= 1).then(|| mat as usize - 1)
        })
        .collect();
    Udf::Node(levelset::viscosity_fn(materials, element_material))
}

/// The `(library, entry)` pairs ported for `case`, empty when none are.
pub fn procedures(case: &str) -> Vec<(&'static str, &'static str)> {
    let case = source_case(case);
    let plain = FIXTURES.iter().filter(|f| f.0 == case).map(|f| (f.1, f.2));
    plain
        .chain(SIM_FIXTURES.iter().filter(|f| f.0 == case).map(|f| (f.1, f.2)))
        .chain(MODEL_FIXTURES.iter().filter(|f| f.0 == case).map(|f| (f.1, f.2)))
        .chain(SECTION_FIXTURES.iter().filter(|f| f.0 == case).map(|f| (f.1, f.2)))
        .chain(MATC_FIXTURES.iter().filter(|f| f.0 == case).map(|f| (f.1, f.2)))
        .collect()
}

/// A new instance of the fixture `case` uses for `Procedure "library" "entry"`,
/// bound to `model`. `None` when that plugin is not ported.
pub fn lookup(case: &str, library: &str, entry: &str, model: Arc<dyn ModelView>) -> Option<Udf> {
    let case = source_case(case);
    FIXTURES
        .iter()
        .find(|f| f.0 == case && f.1 == library && f.2.eq_ignore_ascii_case(entry))
        .map(|f| f.3(model))
}

/// Registers every fixture of `case` (but the Simulation-reading ones,
/// [`install_live`]) into `registry` under the names the
/// case's SIF uses, as new instances. Returns how many were registered; zero
/// means the case has no ported plugins.
pub fn install(case: &str, model: Arc<dyn ModelView>, registry: &UdfRegistry) -> usize {
    let case = source_case(case);
    let mut n = 0;
    for (c, lib, entry, build) in FIXTURES {
        if *c == case {
            registry.register_fortran(lib, entry, build(Arc::clone(&model)));
            n += 1;
        }
    }
    n
}

/// [`install`] with the simulation's own live model view and function
/// registry (`Simulation::live_model`, `Backends::udfs`). Call it before
/// `Simulation::setup`, so initial conditions can use the functions too.
/// The Simulation-reading fixtures are installed here only, with the
/// Simulation section's values as `GetCReal` gives them before the run.
pub fn install_live(case: &str, sim: &mut Simulation, mesh: &dyn MeshView) -> usize {
    let model: Arc<dyn ModelView> = sim.live_model(mesh);
    let mut n = install(case, Arc::clone(&model), &sim.backends.udfs);
    let c = source_case(case);
    if SIM_FIXTURES.iter().any(|f| f.0 == c) {
        let simulation = sim.model.simulation.clone();
        let mut creal = |k: &str| sim.creal(&simulation, k, mesh).map_err(|e| e.to_string());
        let built: Vec<_> = SIM_FIXTURES
            .iter()
            .filter(|f| f.0 == c)
            .map(|(_, lib, entry, build)| (*lib, *entry, build(Arc::clone(&model), &mut creal)))
            .collect();
        for (lib, entry, udf) in built {
            sim.backends.udfs.register_fortran(lib, entry, udf);
            n += 1;
        }
    }
    for (_, lib, entry, build) in SECTION_FIXTURES.iter().filter(|f| f.0 == c) {
        let udf = build(Arc::clone(&model), &sim.model.simulation);
        sim.backends.udfs.register_fortran(lib, entry, udf);
        n += 1;
    }
    for (_, lib, entry, build) in MODEL_FIXTURES.iter().filter(|f| f.0 == c) {
        let udf = build(Arc::clone(&model), sim, mesh);
        sim.backends.udfs.register_fortran(lib, entry, udf);
        n += 1;
    }
    n
}

/// Registers the fixtures of `case` that evaluate keywords with MATC at
/// run time into the simulation's function registry, with `matc` (the
/// simulation's own engine is not `Send`). Call it after [`install_live`].
pub fn install_matc(case: &str, sim: &mut Simulation, mesh: &dyn MeshView, matc: Arc<dyn MatcEngine + Send + Sync>) -> usize {
    let c = source_case(case);
    let Some(&(_, lib, entry)) = MATC_FIXTURES.iter().find(|f| f.0 == c) else { return 0 };
    let model = &sim.model;
    let nb = mesh.n_bulk();
    let bc_of = (0..nb + mesh.n_boundary())
        .map(|t| if t < nb { None } else { model.bc_of_tag(mesh.element(ElemId(t as u32)).tag).map(|b| b - 1) })
        .collect();
    let bcs = model.boundary_conditions.clone();
    let live: Arc<dyn ModelView> = sim.live_model(mesh);
    let udfs = Arc::clone(&sim.backends.udfs);
    let f = crate::time_profile::time_profile_fn(live, bcs, bc_of, matc, Arc::clone(&udfs), stdout_sink());
    sim.backends.udfs.register_fortran(lib, entry, Udf::Node(f));
    1
}

/// The fixtures [`install_matc`] registers: `TimeProfileBC/TimeProfile.F90`.
const MATC_FIXTURES: &[(&str, &str, &str)] = &[("TimeProfileBC", "TimeProfile", "TimeProfile")];

/// A solver procedure or an element assembly routine.
#[derive(Clone, Copy)]
enum Hook {
    Solver(SolverFactory),
    Assembly(fn() -> Box<dyn ElementAssembly>),
}

/// The `PoissonAssembly.f90` cases. The file is the same in all of them (up
/// to declaration order and unused `USE` lines).
const POISSON_ASSEMBLY_CASES: [&str; 11] = [
    "CoupledPoisson1",
    "CoupledPoisson2",
    "CoupledPoisson3",
    "CoupledPoisson4",
    "CoupledPoisson5",
    "CoupledPoisson6",
    "CoupledPoisson7",
    "CoupledPoisson8",
    "CoupledPoisson9",
    "BlockPoisson1",
    "BlockPoisson2",
];

/// `(case, library, entry, hook)` for the cases with one source per case.
const HOOKS: &[(&str, &str, &str, Hook)] = &[
    ("1dtests", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::nodal_factory)),
    ("1dtests_MeshLevels", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::nodal_factory)),
    ("ExtrudedMesh", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::condensing_factory)),
    ("ExtrudedMeshBaseline1", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::condensing_factory)),
    // ExtrudedMesh's Poisson, vectorised and assembled by mesh colour; the
    // same system up to rounding (see `poisson_solver`).
    ("PoissonThreaded", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::condensing_factory)),
    ("PoissonThreaded2", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::condensing_factory)),
    ("PoissonThreaded3", "Poisson", "PoissonSolver", Hook::Solver(poisson_solver::condensing_factory)),
    ("tresca", "Tresca", "TrescaSolver", Hook::Solver(tresca::factory)),
    ("ElementUnitTest_h1", "SingleElements", "SingleElements", Hook::Solver(single_elements::factory)),
    // The same source as `_h1`, on `Element = "p:1"`.
    ("ElementUnitTest_p1", "SingleElements", "SingleElements", Hook::Solver(single_elements::factory)),
    ("SD_ElementUnitTest_p1", "SingleElements", "SingleElements", Hook::Solver(single_elements::factory)),
    ("ModelPDEhandle", "ModelPDEhandle", "AdvDiffSolver", Hook::Solver(model_pde_handle::factory)),
    // `src/ModelPDEhandle.F90`, the library's.
    ("ModelPDEipadapt", "ModelPDEhandle", "AdvDiffSolver", Hook::Solver(model_pde_handle::library_factory)),
    ("ModelPDEipsplit", "ModelPDEhandle", "AdvDiffSolver", Hook::Solver(model_pde_handle::library_factory)),
    ("LinearFormsAssembly", "LinearFormsAssembly", "LinearFormsAssembly", Hook::Solver(linear_forms_assembly::factory)),
    ("SD_LinearFormsAssembly", "LinearFormsAssembly", "LinearFormsAssembly", Hook::Solver(linear_forms_assembly::sd_factory)),
    // No `AdvDiffSolver` in the library: Elmer runs `_bulk` and `_boundary` in steps.
    ("ModelPDEsplitted", "ModelPDEsplitted", "AdvDiffSolver", Hook::Solver(model_pde_splitted::factory)),
    ("SD_ModelPDEsplitted", "ModelPDEsplitted", "AdvDiffSolver", Hook::Solver(model_pde_splitted::factory)),
    // The same system vectorised and assembled by mesh colour, up to
    // rounding (see `model_pde_splitted`).
    ("ModelPDEthreaded", "ModelPDEthreaded", "AdvDiffSolver", Hook::Solver(model_pde_splitted::factory)),
    ("SD_ModelPDEthreaded", "ModelPDEthreaded", "AdvDiffSolver", Hook::Solver(model_pde_splitted::factory)),
    ("ModelPDEevol", "ModelPDEevol", "AdvDiffSolver", Hook::Solver(model_pde_splitted::factory)),
    ("SD_ModelPDEevol", "ModelPDEevol", "AdvDiffSolver", Hook::Solver(model_pde_splitted::factory)),
    ("PoissonML", "PoissonML", "PoissonSolver", Hook::Solver(poisson_ml::factory)),
    ("StokesPFEM", "Stokes1", "StokesSolver", Hook::Solver(stokes_pfem::factory)),
    ("Q1Q0", "Q1Q0", "StokesSolver", Hook::Solver(q1q0::factory)),
    ("SlaveSolverSlots", "CountSolver", "CountSolver", Hook::Solver(count_solver::factory)),
    ("KeywordCompare", "KeywordCompare", "KeywordCompare", Hook::Solver(keyword_compare::factory)),
    ("KeywordCompare4", "KeywordCompareBC", "KeywordCompare", Hook::Solver(keyword_compare::bc_factory)),
    ("KeywordCompare2", "KeywordCompareReal", "KeywordCompare", Hook::Solver(keyword_compare::real_factory)),
    ("KeywordCompare3", "KeywordCompareRealVec", "KeywordCompare", Hook::Solver(keyword_compare::real_factory)),
    ("KeywordCompare5", "KeywordCompareTensor", "KeywordCompare", Hook::Solver(keyword_compare::tensor_factory)),
    // The same source as `CountSolver2.F90`.
    ("SlaveSolverSlotsScan", "CountSolver2", "CountSolver", Hook::Solver(count_solver::factory)),
    ("AdvReactDG_P", "AdvReactDG_P", "AdvectionReactionSolver", Hook::Solver(adv_react_dg_p::factory)),
    ("BlockLinElast1", "BlockLinElast", "BulkAssembly", Hook::Assembly(|| Box::new(block_lin_elast::BlockLinElastBulk))),
    ("BlockPoisson3", "BlockPoissonAssembly", "BulkAssembly", Hook::Assembly(|| Box::new(BlockPoissonBulk::default()))),
    ("SD_BlockLinElast1", "BlockLinElast", "BulkAssembly", Hook::Assembly(|| Box::new(block_lin_elast::BlockLinElastBulk))),
    // One `BenchmarkShell.F90` in all five shell cases.
    ("p-FEM_two_solvers", "BenchmarkShell", "ShellSolver", Hook::Solver(benchmark_shell::factory)),
    ("SD_p-FEM_two_solvers", "BenchmarkShell", "ShellSolver", Hook::Solver(benchmark_shell::factory)),
    ("p-FEM_with_varying_p", "BenchmarkShell", "ShellSolver", Hook::Solver(benchmark_shell::factory)),
    ("SD_p-FEM_with_varying_p", "BenchmarkShell", "ShellSolver", Hook::Solver(benchmark_shell::factory)),
    ("SD_Classical2DShell", "BenchmarkShell", "ShellSolver", Hook::Solver(benchmark_shell::factory)),
    // The same source as `SD_Classical2DShell`; the case sets `Serendipity
    // P Elements = False`.
    ("Classical2DShell", "BenchmarkShell", "ShellSolver", Hook::Solver(benchmark_shell::factory)),
    ("L2ndDerivatives", "L2ndDerivativesTest", "TestSolver", Hook::Solver(l2nd_derivatives::factory)),
    ("P2ndDerivatives", "P2ndDerivativesTest", "TestSolver", Hook::Solver(crate::p2nd_derivatives::factory_plain)),
    ("H1BasisEvaluation", "H1BasisEvaluation", "H1BasisEvaluation", Hook::Solver(crate::h1_basis_evaluation::factory)),
    ("SD_H1BasisEvaluation", "H1BasisEvaluation", "H1BasisEvaluation", Hook::Solver(crate::h1_basis_evaluation::factory_sd)),
    ("SD_P2ndDerivatives", "P2ndDerivativesTest", "TestSolver", Hook::Solver(crate::p2nd_derivatives::factory)),
    ("StokesProj", "Pressure", "PressureSolver", Hook::Solver(stokes_proj::pressure_factory)),
    ("StokesProj", "Velocity", "VelocitySolver", Hook::Solver(stokes_proj::velocity_factory)),
    ("bentonite", "BentoniteSolver", "BentoniteSolver", Hook::Solver(bentonite::factory)),
    ("ElementUnitTest_edge", "SingleEdgeElements", "SingleEdgeElements", Hook::Solver(single_edge_elements::factory)),
    ("ElementUnitTest_edge_piola", "SingleEdgeElements", "SingleEdgeElements", Hook::Solver(single_edge_elements::factory)),
    (
        "ElementUnitTest_edge_quadratic",
        "SingleEdgeElements",
        "SingleEdgeElements",
        Hook::Solver(single_edge_elements::factory),
    ),
    ("RaviartThomas2D", "ComputeError", "IntegrateError", Hook::Solver(compute_error::factory)),
    ("BDM2D", "ComputeError", "IntegrateError", Hook::Solver(compute_error::factory)),
    ("RaviartThomas3D", "ComputeError", "IntegrateError", Hook::Solver(compute_error::factory_3d)),
    // RaviartThomas3D's source up to the sizes of its local arrays.
    ("BDM3D", "ComputeError", "IntegrateError", Hook::Solver(compute_error::factory_3d)),
    ("SecondOrderEdgeElement2D", "EdgeElementTest", "EdgeElementSolver", Hook::Solver(edge_element_test::factory_2d)),
    ("HelmholtzEdge", "Hrot", "HrotSolver", Hook::Solver(hrot::factory)),
    ("HelmholtzFace", "Helmholtz", "HelmholtzHDIVSolver", Hook::Solver(hrot::factory_hdiv)),
    ("SecondOrderEdgeElement3D", "EdgeElementTest", "EdgeElementSolver", Hook::Solver(edge_element_test::factory_3d)),
    (
        "SecondOrderEdgeElement2D_BCs",
        "EdgeFEInterpolationTest",
        "BestApproximationSolver",
        Hook::Solver(edge_fe_interpolation::factory),
    ),
    (
        "SecondOrderEdgeElement3D_BCs",
        "EdgeFEInterpolationTest",
        "BestApproximationSolver",
        Hook::Solver(edge_fe_interpolation::factory),
    ),
    ("FaceElement2D_BCs", "FaceFEInterpolationTest", "BestApproximationSolver", Hook::Solver(face_fe_interpolation::factory)),
    // fem/src/modules/SunAngle.F90, built into the case as `./SunAngle`.
    ("SunAngle", "./SunAngle", "SunAngleSolver", Hook::Solver(sun_angle::factory)),
    ("MeshColour", "MeshColour", "MeshColour", Hook::Solver(mesh_colour::factory)),
    ("FaceElement3D_BCs", "FaceFEInterpolationTest", "BestApproximationSolver", Hook::Solver(face_fe_interpolation::factory)),
    // `PoissonPFEM/Poisson.f90` on p-elements, ported in `elmer-pdofs`.
    ("PoissonPFEM", "Poisson", "PoissonSolver", Hook::Solver(elmer_pdofs::solver::poisson_pfem)),
    // `CurvedBndryPFEM/Poisson.f90`: the mesh moved onto a circle first.
    ("CurvedBndryPFEM", "./Poisson", "PoissonSolver", Hook::Solver(curved_bndry_pfem::factory)),
    ("SD_CurvedBndryPFEM", "./Poisson", "PoissonSolver", Hook::Solver(curved_bndry_pfem::factory)),
    // `CurvedBndryPFEM2/Poisson.f90`: the plain p Poisson on the mesh a p
    // MeshSolve has curved.
    ("CurvedBndryPFEM2", "./Poisson", "PoissonSolver", Hook::Solver(curved_bndry_pfem::factory2)),
    ("SD_CurvedBndryPFEM2", "./Poisson", "PoissonSolver", Hook::Solver(curved_bndry_pfem::factory2)),
    // The same source up to blank lines.
    ("SD_PoissonPFEM", "Poisson", "PoissonSolver", Hook::Solver(elmer_pdofs::solver::poisson_pfem)),
    // The same `Poisson.f90` as SD_PoissonPFEM's, on solver-specific meshes.
    ("SolverSpecificMeshes", "Poisson", "PoissonSolver", Hook::Solver(elmer_pdofs::solver::poisson_pfem)),
    ("SD_SolverSpecificMeshes", "Poisson", "PoissonSolver", Hook::Solver(elmer_pdofs::solver::poisson_pfem)),
    // `pmultg/Poisson.f90` (also `SD_pmultg`): the same plugin, `LocalMatrix`
    // on `nd + nb` functions and `LCondensate` of the non-global bubbles.
    ("pmultg", "./Poisson", "PoissonSolver", Hook::Solver(elmer_pdofs::solver::poisson_pfem)),
    ("SD_pmultg", "./Poisson", "PoissonSolver", Hook::Solver(elmer_pdofs::solver::poisson_pfem)),
    // `EdgeElementInterpolation/EdgeElementSolve.f90`.
    ("EdgeElementInterpolation", "EdgeElementSolve", "EdgeElementSolver", Hook::Solver(edge_element_solve::factory)),
    // `ParticleFallingBlock/CalculateFraction.F90`.
    ("ParticleFallingBlock", "CalculateFraction", "CalculateFraction", Hook::Solver(calculate_fraction::factory)),
    // `Shell_With_NormalSolver/CylinderNormalSolver.F90`.
    ("Shell_With_NormalSolver", "CylinderNormalSolver", "NormalSolver", Hook::Solver(cylinder_normal::factory)),
    // `L2norm/Difference.f90`.
    ("L2norm", "./Difference", "DifferenceSolver", Hook::Solver(difference::factory)),
    ("1sttime", "TimeIntegrate", "TimeIntTest", Hook::Solver(time_integrate::first_factory)),
    ("2ndtime", "TimeIntegrate", "TimeIntTest", Hook::Solver(time_integrate::second_factory)),
];

/// Edits a solver section.
type SectionInit = fn(&mut ParamMap);

/// `<Proc>_init` routines that only edit their solver section, before its
/// variable exists: `(case, library, entry, edit)`.
const SECTION_INITS: &[(&str, &str, &str, SectionInit)] = &[
    ("L2norm", "Difference", "DifferenceSolver", difference::init_section),
    ("Shell_With_NormalSolver", "CylinderNormalSolver", "NormalSolver", cylinder_normal::init_section),
    ("ElementUnitTest_h1", "SingleElements", "SingleElements", single_elements::init_section),
    ("SunAngle", "SunAngle", "SunAngleSolver", sun_angle::init_section),
    ("2ndtime", "TimeIntegrate", "TimeIntTest", time_integrate::init_second),
    ("MeshColour", "MeshColour", "MeshColour", mesh_colour::init_section),
    ("ElementUnitTest_p1", "SingleElements", "SingleElements", single_elements::init_section),
    ("SD_ElementUnitTest_p1", "SingleElements", "SingleElements", single_elements::init_section),
    ("ElementUnitTest_edge", "SingleEdgeElements", "SingleEdgeElements", single_edge_elements::init_section),
    ("HelmholtzEdge", "Hrot", "HrotSolver", hrot::init_section),
    ("HelmholtzFace", "Helmholtz", "HelmholtzHDIVSolver", hrot::init_section),
    ("ElementUnitTest_edge_piola", "SingleEdgeElements", "SingleEdgeElements", single_edge_elements::init_section),
    ("ElementUnitTest_edge_quadratic", "SingleEdgeElements", "SingleEdgeElements", single_edge_elements::init_section),
    (
        "SecondOrderEdgeElement2D_BCs",
        "EdgeFEInterpolationTest",
        "BestApproximationSolver",
        edge_fe_interpolation::init_section,
    ),
    (
        "SecondOrderEdgeElement3D_BCs",
        "EdgeFEInterpolationTest",
        "BestApproximationSolver",
        edge_fe_interpolation::init_section,
    ),
];

fn hooks(case: &str) -> impl Iterator<Item = (&'static str, &'static str, Hook)> + '_ {
    let case = source_case(case);
    let assembly = POISSON_ASSEMBLY_CASES.contains(&case).then_some([
        ("PoissonAssembly", "BulkAssembly", Hook::Assembly(|| Box::new(PoissonBulk::default()))),
        ("PoissonAssembly", "BoundaryAssembly", Hook::Assembly(|| Box::new(PoissonBoundary::default()))),
    ]);
    assembly
        .into_iter()
        .flatten()
        .chain(HOOKS.iter().filter(move |h| h.0 == case).map(|h| (h.1, h.2, h.3)))
}

/// The `(library, entry)` solver procedures and assembly routines ported for
/// `case`, empty when none are.
pub fn hook_procedures(case: &str) -> Vec<(&'static str, &'static str)> {
    hooks(case).map(|(lib, entry, _)| (lib, entry)).collect()
}

/// Registers the solver procedures and element assembly routines of `case`
/// into `registry` under the names its SIF uses (`registry` ignores a
/// `./` directory part and a `.so` suffix). Every routine instance the
/// solver builds from them starts with fresh `SAVE`d state. Returns how many
/// were registered.
pub fn register(case: &str, registry: &mut SolverRegistry) -> usize {
    let mut n = 0;
    for (lib, entry, hook) in hooks(case) {
        match hook {
            Hook::Solver(f) => registry.register(lib, entry, f),
            Hook::Assembly(build) => registry.register_assembly(lib, entry, Arc::new(move |_| Ok(build()))),
        }
        n += 1;
    }
    n
}

/// Runs the `<Proc>_init` section edits of `case`'s plugins on the solver
/// sections that name them (Elmer calls `_init` before it creates the
/// solver's variable). Call it on the model before `Simulation::new`.
/// Returns how many sections were edited.
pub fn init_sections(case: &str, model: &mut Model) -> usize {
    let case = source_case(case);
    let mut n = 0;
    for p in &mut model.solvers {
        let Some((lib, entry)) = procedure_of(p) else { continue };
        let lib = lib.rsplit('/').next().unwrap_or(&lib).to_string();
        let found = SECTION_INITS
            .iter()
            .find(|i| i.0 == case && i.1.eq_ignore_ascii_case(&lib) && i.2.eq_ignore_ascii_case(&entry));
        if let Some(init) = found {
            (init.3)(p);
            n += 1;
        }
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mpi_test_names_use_their_directory() {
        assert_eq!(source_case("HeatControlExplicit_np3"), "HeatControlExplicit");
        assert_eq!(source_case("passive_np8"), "passive");
        for keep in ["HeatControlExplicit", "x_np", "_np3", "a_npx", "1dtests"] {
            assert_eq!(source_case(keep), keep);
        }
        assert_eq!(procedures("HeatControlExplicit_np3"), procedures("HeatControlExplicit"));
        assert!(!procedures("HeatControlExplicit_np3").is_empty());
    }
}
