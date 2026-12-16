@page Documentation_Map Documentation Map

@anchor _Map

This is the primary structural entry point for PICurv documentation.
Use this page instead of the raw generated page dump.

@tableofcontents

@section p47_lifecycle_axis_sec 1. Simulation Lifecycle

@subsection p47_lifecycle_design_sec 1.1 Design and Setup

- **@subpage 01_Installation**
- **@subpage 02_Tutorial_Programmatic_Grid**
- **@subpage 03_Tutorial_File-Based_Grid**
- **@ref 07_Case_Reference**
- **@ref 08_Solver_Reference**
- **@ref 09_Monitor_Reference**
- **@ref 10_Post_Processing_Reference**
- **@ref 48_Grid_Generator_Guide**
- **@ref 44_Boundary_Conditions_Guide**
- **@ref 45_Particle_Initialization_and_Restart**

@subsection p47_lifecycle_run_sec 1.2 Run and Monitor

- **@ref 05_The_Conductor_Script**
- **@ref 49_Workflow_Recipes_and_Config_Cookbook**
- **@ref 06_Simulation_Anatomy**
- **@ref 52_Run_Artifact_Lifecycle_Contract**
- **@ref 61_Storage_Management_Guide**
- **@subpage 53_Search_Robustness_Metrics_Reference**
- **@ref 36_Cluster_Run_Guide**
- **@ref 37_Sweep_Studies_Guide**
- **@ref 04_Visualization_Tutorial**

@subsection p47_lifecycle_debug_sec 1.3 Debug and Validate

- **@ref 39_Common_Fatal_Errors**
- **@ref 40_Testing_and_Quality_Guide**
- **@ref 12_Capabilities_Summary**
- **@ref 62_Capability_Status_Vocabulary** — status words, the known-defect disclosure rule, and evidence facets
- **@ref 63_Page_Type_Contract** — the four page types, what each owes the reader, and what each must refuse
- **@ref 64_Documentation_Extension_Framework** — capability, family, and subsystem contracts, lifecycle gates, and concern modules
- **@ref 65_Example_Catalog** — every shipped example, what it demonstrates, and its evidence kind
- **@ref 66_Evidence_Matrix** — capability-by-evidence view for assessing result credibility
- **@ref 67_Troubleshooting** — symptom-driven diagnosis, cheapest checks first
- **@ref 68_Glossary** — PICurv terms, CFD terms used precisely, and renamed spellings
- **@ref 69_Scientific_Writing_Handoff** — what the foundational method pages owe, and the scaffolding already in place
- **@ref 70_Case_Design_Guide** — building a case from scratch, in the order the decisions constrain each other
- **@subpage 71_Invariant_Contracts** — guarantees the system maintains, and which are enforced versus merely tracked

@section p47_artifact_axis_sec 2. Configuration and Artifacts

@subsection p47_artifact_yaml_sec 2.1 YAML Contracts and Ingestion

- **@ref 14_Config_Contract**
- **@ref 15_Config_Ingestion_Map**
- **@ref 16_Config_Extension_Playbook**
- **@subpage 17_Workflow_Extensibility**
- **@ref 48_Grid_Generator_Guide**
- **@ref 49_Workflow_Recipes_and_Config_Cookbook**

@subsection p47_artifact_runtime_sec 2.2 Runtime and Artifacts

- **@ref 33_Initial_Conditions**
- **@ref 34_Particle_Model_Overview**
- **@ref 45_Particle_Initialization_and_Restart**
- **@ref 52_Run_Artifact_Lifecycle_Contract**
- **@ref 61_Storage_Management_Guide**

@section p47_methods_axis_sec 3. Numerical Methods and Models

- **@ref 21_Methods_Overview**
- **@ref 22_CURVIB_Method**
- **@subpage 23_Fractional_Step_Method**
- **@subpage 24_Dual_Time_Picard_Jameson_RK**
- **@subpage 25_Pressure_Poisson_GMRES_Multigrid**
- **@subpage 26_Walking_Search_Method**
- **@subpage 27_Trilinear_Interpolation_and_Projection**
- **@ref 53_Search_Robustness_Metrics_Reference**
- **@ref 28_IEM_and_Statistical_Averaging**
- **@ref 31_Momentum_Solvers**
- **@ref 55_Newton_Krylov_Momentum_Solver** — matrix-free Newton--Krylov momentum solver.
- **@ref 32_Analytical_Solutions**

@section p47_runtime_axis_sec 4. Runtime and Source Architecture

- **@ref 13_Code_Architecture**
- **@ref 20_Grid_Cell_Architecture_Guide**
- **@ref 46_C_Runtime_Execution_Map**
- **@ref 56_Field_Identity_and_Layout_Catalog** — typed Eulerian and persistent particle field contracts
- **@ref 57_Future_Architecture_Specifications** — proposed-architecture status and dependency index
- **@ref 58_Field_Statistics** — window semantics, weighting, checkpoint state, derived quantities, and extension points
- **@ref 72_LES_Turbulence_Closure** — subgrid closure formulation, the Germano-Lilly procedure, averaging, limiting, and diagnostics
- **@subpage 60_Field_Statistics_Planned_Extensions** — spatial targets, further products, histories, and their dependency order
- **@subpage 59_Function_Identity_and_Observability_Specification** — deferred logging/profiling identity optimization
- **@ref 35_API_Documentation_Status**

@section p47_operations_axis_sec 5. Operations and Quality

- **@ref 36_Cluster_Run_Guide**
- **@ref 37_Sweep_Studies_Guide**
- **@ref 61_Storage_Management_Guide**
- **@ref 39_Common_Fatal_Errors**
- **@ref 40_Testing_and_Quality_Guide**
- **@ref 29_Maintenance_Backlog**

@section p47_repo_axis_sec 6. Repository and Documentation Navigation

- **@ref 30_Repository_Navigation**
- **@ref 18_Changelog**

@section p47_ref_axis_sec 7. Generated Reference Views

This section is for maintainers who need code-symbol navigation views instead of prose guides.

- **File List by type (headers/sources/scripts):** `files_structured.html`
- **Data Structures by solver module:** `annotated_structured.html`
- **Raw Doxygen indices (unstructured):** `files.html`, `annotated.html`, `globals.html`
