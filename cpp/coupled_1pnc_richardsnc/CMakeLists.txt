# create a link to the grid file and the input file in the build directory
dune_symlink_to_source_files(FILES "python" "input" "grids" "modelparameter" "results")

add_executable(coupled_1p2c EXCLUDE_FROM_ALL coupled_1p2c.cc)
target_compile_definitions(coupled_1p2c PUBLIC DGF PUBLIC DGF)
target_include_directories(coupled_1p2c PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

add_executable(coupled_periodic_1p2c EXCLUDE_FROM_ALL coupled_periodic_1p2c.cc)
target_compile_definitions(coupled_periodic_1p2c PUBLIC DGF)
target_include_directories(coupled_periodic_1p2c PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

# add_executable(coupled_1pnc_richards_ug EXCLUDE_FROM_ALL coupled_stomata.cc)
# target_compile_definitions(coupled_1pnc_richards_ug PUBLIC DGF GRIDTYPE=Dune::UGGrid<3>)

add_executable(coupled_1p2c_rb EXCLUDE_FROM_ALL coupled_1p2c.cc)
target_compile_definitions(coupled_1p2c_rb PUBLIC ROOTBOX)
target_include_directories(coupled_1p2c_rb PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

# analytic Jacobian (soil, roots and root-soil coupling), see coupled_1p2c_analytic.cc
add_executable(coupled_1p2c_analytic EXCLUDE_FROM_ALL coupled_1p2c_analytic.cc)
target_compile_definitions(coupled_1p2c_analytic PUBLIC DGF)
target_include_directories(coupled_1p2c_analytic PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

add_executable(coupled_1p2c_analytic_rb EXCLUDE_FROM_ALL coupled_1p2c_analytic.cc)
target_compile_definitions(coupled_1p2c_analytic_rb PUBLIC ROOTBOX)
target_include_directories(coupled_1p2c_analytic_rb PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

# as coupled_1p2c_analytic_rb, with the block-diagonal AMG-preconditioned BiCGSTAB solver instead of the ILU0 one
add_executable(coupled_1p2c_analytic_rb_amg EXCLUDE_FROM_ALL coupled_1p2c_analytic.cc)
target_compile_definitions(coupled_1p2c_analytic_rb_amg PUBLIC ROOTBOX LINEARSOLVERTYPE=BlockDiagAMGBiCGSTABSolver)
target_include_directories(coupled_1p2c_analytic_rb_amg PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

# as coupled_1p2c_analytic_rb, with AMG for the soil block (hierarchy reused within a time step, LinearSolver.AMGReuse)
# and UMFPack for the root block, see dumux/linear/blockdiagamgumfpacksolver.hh (needs libsuitesparse-dev)
add_executable(coupled_1p2c_analytic_rb_amgumf EXCLUDE_FROM_ALL coupled_1p2c_analytic.cc)
target_compile_definitions(coupled_1p2c_analytic_rb_amgumf PUBLIC ROOTBOX LINEARSOLVERTYPE=BlockDiagAMGUMFPackBiCGSTABSolver)
target_include_directories(coupled_1p2c_analytic_rb_amgumf PRIVATE
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/structural
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/functional
    ${PROJECT_SOURCE_DIR}/../CPlantBox/src/external/tinyxml2
)

# optionally set cmake build type (Release / Debug / RelWithDebInfo)
set(CMAKE_BUILD_TYPE RelWithDebInfo)
