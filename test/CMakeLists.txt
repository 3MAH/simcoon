# Test files for simcoon
# Listed explicitly to ensure CMake detects changes

# Test source files (relative to CMAKE_SOURCE_DIR)
set(TEST_SRCS
  # Libraries - Continuum Mechanics
  test/Libraries/Continuum_mechanics/Tconstitutive.cpp
  test/Libraries/Continuum_mechanics/Tcontimech.cpp
  test/Libraries/Continuum_mechanics/Tcriteria.cpp
  test/Libraries/Continuum_mechanics/Tdamage.cpp
  test/Libraries/Continuum_mechanics/Tderivatives.cpp
  test/Libraries/Continuum_mechanics/Thyperelastic.cpp
  test/Libraries/Continuum_mechanics/Tkinematics.cpp
  test/Libraries/Continuum_mechanics/Tobjective_rates.cpp
  test/Libraries/Continuum_mechanics/Trecovery_props.cpp
  test/Libraries/Continuum_mechanics/Tstress.cpp
  test/Libraries/Continuum_mechanics/Ttensor.cpp
  test/Libraries/Continuum_mechanics/Ttransfer.cpp

  # Libraries - Homogenization
  test/Libraries/Homogenization/Teshelby.cpp

  # Libraries - Phase
  test/Libraries/Phase/Tmaterial_characteristics.cpp
  test/Libraries/Phase/Tstate_variables.cpp

  # Libraries - Solver
  test/Libraries/Solver/Tstep.cpp

  # Libraries - Maths
  test/Libraries/Maths/Tlagrange.cpp
  test/Libraries/Maths/Tnum_solve.cpp
  test/Libraries/Maths/Tparallel.cpp
  test/Libraries/Maths/Trotation.cpp
  test/Libraries/Maths/Trotation_class.cpp
  test/Libraries/Maths/Tstats.cpp

  # Libraries - Umat
  test/Libraries/Umat/TAba2sim.cpp
  test/Libraries/Umat/Ttangent_assembly.cpp
  test/Libraries/Umat/Treturn_mapping.cpp
  test/Libraries/Umat/Tcpp_ccp_robustness.cpp
  test/Libraries/Umat/Ttangent_EPICP.cpp
  test/Libraries/Umat/Ttangent_EPHIL.cpp
  test/Libraries/Umat/Ttangent_EPCHA.cpp
  test/Libraries/Umat/Ttangent_EPJCK.cpp
  test/Libraries/Umat/Tumat_conventions.cpp
  test/Libraries/Umat/Tcondensed_states.cpp
  test/Libraries/Umat/Tthermo_finite.cpp
  test/Libraries/Umat/Tabaqus_finite.cpp
  test/Libraries/Umat/Tumat_singleM.cpp
  test/Libraries/Umat/Tumat_singleT.cpp
  test/Libraries/Umat/Tusermat_singleM.cpp
  test/Libraries/Umat/Tdamage_LLD_0.cpp
  test/Libraries/Umat/Tunified_TR.cpp
  test/Libraries/Umat/Tsma_dissipation.cpp
  test/Libraries/Umat/Modular/Tmodular_umat.cpp
  test/Libraries/Umat/Modular/Tmodular_umat_cache.cpp
  test/Libraries/Umat/Treference_umats.cpp
  test/Libraries/Umat/Ttutorial_umat.cpp

  # UMATs
  test/Umats/UMEXT/TUMEXT.cpp
)

# External test files (non-MSVC only)
set(TEST_EXTERN
  test_extern/Umats/UMABA/TUMABA.cpp
  test_extern/Umats/UMANS/TUMANS.cpp
)

# Add test executables
foreach(testSrc ${TEST_SRCS})
  add_simcoon_test(${testSrc})
endforeach()

# Reference oracle kernels: the legacy UMAT implementations removed in the
# modular rationalization, kept verbatim under reference_kernels/ and compiled
# ONLY into Treference_umats (never into libsimcoon) to validate the modular
# adapters against independent physics.
file(GLOB REFERENCE_KERNEL_SRCS ${CMAKE_SOURCE_DIR}/test/Libraries/Umat/reference_kernels/*.cpp)
target_sources(Treference_umats PRIVATE ${REFERENCE_KERNEL_SRCS})
target_include_directories(Treference_umats PRIVATE ${CMAKE_SOURCE_DIR}/test/Libraries/Umat)

# Tutorial UMAT (examples/umat_tutorial): compiled into its validation test so
# the hands-on tutorial code is continuously checked against EPICP, the shared
# tangent assembly, and a finite-difference Jacobian.
target_sources(Ttutorial_umat PRIVATE ${CMAKE_SOURCE_DIR}/examples/umat_tutorial/umat_tutorial_J2.cpp)
target_include_directories(Ttutorial_umat PRIVATE ${CMAKE_SOURCE_DIR}/examples/umat_tutorial)

# The Abaqus entries (software/umat_singleM.cpp, umat_singleT.cpp) each define umat_: one test
# executable per entry (both on Tumat_single.hpp), calling it as Abaqus does.
target_sources(Tumat_singleM PRIVATE ${CMAKE_SOURCE_DIR}/software/umat_singleM.cpp)
target_sources(Tumat_singleT PRIVATE ${CMAKE_SOURCE_DIR}/software/umat_singleT.cpp)
# The Ansys entry (usermat_), checked against the Abaqus one in the same executable
target_sources(Tusermat_singleM PRIVATE ${CMAKE_SOURCE_DIR}/software/usermat_singleM.cpp ${CMAKE_SOURCE_DIR}/software/umat_singleM.cpp)

# Add external test executables (non-MSVC only)
if(NOT MSVC)
  foreach(testSrc ${TEST_EXTERN})
    add_simcoon_test(${testSrc})
  endforeach()
  # TUMANS loads the plugin itself: libsimcoon links dylib PRIVATE, so its headers are not inherited
  target_link_libraries(TUMANS PRIVATE dylib)
endif()
