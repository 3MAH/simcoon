# CMakeLists.txt for Python bindings
# This is called from the parent CMakeLists.txt when building Python bindings
#
# Two modes:
#   1. SKBUILD (pip install): Bundle libsimcoon with _core in wheel, RPATH=$ORIGIN
#   2. CONDA_BUILD (conda-build): Link to system libsimcoon, install to site-packages

if(DEFINED SKBUILD)
  message(STATUS "Building Python bindings for wheel (scikit-build-core)")
elseif(CONDA_BUILD)
  message(STATUS "Building Python bindings for conda")
else()
  message(STATUS "Building Python bindings (standalone)")
endif()

# All dependencies (Python, pybind11, Armadillo, simcoon) are already found by parent

################################################################################
# SIMCOON PYBIND11 MODULE (_core)

pybind11_add_module(_core
  # Main wrapper
  src/python_wrappers/python_module.cpp

  # Continuum Mechanics
  src/python_wrappers/Libraries/Continuum_mechanics/constitutive.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/contimech.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/criteria.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/damage.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/hyperelastic.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/kinematics.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/Leff.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/objective_rates.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/recovery_props.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/sma.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/stress.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/tensor.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/transfer.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/umat.cpp
  src/python_wrappers/Libraries/Continuum_mechanics/pyumat.cpp

  # Homogenization
  src/python_wrappers/Libraries/Homogenization/eshelby.cpp

  # Material

  # Maths
  src/python_wrappers/Libraries/Maths/lagrange.cpp
  src/python_wrappers/Libraries/Maths/rotation.cpp

  # Phase
  src/python_wrappers/Libraries/Phase/phases.cpp

  # Solver (the file-driven bindings left with the JSON-only migration: solver_run only)
  src/python_wrappers/Libraries/Solver/solver_run.cpp
)

# Set RPATH based on build mode
if(CONDA_BUILD)
  # Conda: link to system libsimcoon in $PREFIX/lib
  if(APPLE)
    set_target_properties(_core PROPERTIES
        INSTALL_RPATH "@loader_path/../../../"
        BUILD_WITH_INSTALL_RPATH ON
    )
  elseif(UNIX)
    set_target_properties(_core PROPERTIES
        INSTALL_RPATH "$ORIGIN/../../../"
        BUILD_WITH_INSTALL_RPATH ON
    )
  endif()
else()
  # Wheel: libsimcoon is in same directory as _core
  if(APPLE)
    # @loader_path          → find libsimcoon.dylib next to _core.so
    # @loader_path/../../.. → $CONDA_PREFIX/lib (conda's libomp.dylib)
    # /usr/local/lib        → CI / manual installs
    # /opt/homebrew/opt/libomp/lib → Homebrew on Apple Silicon
    set_target_properties(_core PROPERTIES
        INSTALL_RPATH "@loader_path;@loader_path/../../..;/usr/local/lib;/opt/homebrew/opt/libomp/lib"
        BUILD_WITH_INSTALL_RPATH ON
    )
  elseif(UNIX)
    set_target_properties(_core PROPERTIES
        INSTALL_RPATH "$ORIGIN"
        BUILD_WITH_INSTALL_RPATH ON
    )
  endif()
endif()

# Set output file extension
if(MSVC)
  set_target_properties(_core PROPERTIES PREFIX "" SUFFIX ".pyd")
else()
  set_target_properties(_core PROPERTIES PREFIX "" SUFFIX ".so")
endif()

# Add include directories for Python wrapper headers
target_include_directories(_core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# Link dependencies (simcoon provides Armadillo transitively)
target_link_libraries(_core PRIVATE Python3::Module simcoon)
if(WIN32)
  # MSVC (vcpkg): BLAS/LAPACK explicitly, as for libsimcoon (root CMakeLists.txt)
  target_link_libraries(_core PRIVATE ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
endif()

# Threading (parallel.hpp): GCD on macOS, OpenMP on Linux, std::thread on Windows.
if(APPLE)
  message(STATUS "macOS: using Grand Central Dispatch for parallelism")
elseif(WIN32)
  message(STATUS "Windows: parallel loops on std::thread; OpenMP not linked")
else()
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(_core PRIVATE OpenMP::OpenMP_CXX)
    message(STATUS "Linux: using OpenMP for parallelism")
  else()
    message(STATUS "OpenMP not found — serial fallback")
  endif()
endif()

################################################################################
# INSTALL

if(CONDA_BUILD)
  # Conda: Install to site-packages/simcoon/
  # Get Python site-packages path
  execute_process(
    COMMAND ${Python3_EXECUTABLE} -c "import sysconfig; print(sysconfig.get_path('purelib'))"
    OUTPUT_VARIABLE PYTHON_SITE_PACKAGES_RAW
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  # Convert Windows backslashes to forward slashes to avoid CMake escape issues
  file(TO_CMAKE_PATH "${PYTHON_SITE_PACKAGES_RAW}" PYTHON_SITE_PACKAGES)
  message(STATUS "Python site-packages: ${PYTHON_SITE_PACKAGES}")

  # Install _core.so to site-packages/simcoon/
  install(TARGETS _core
          LIBRARY DESTINATION ${PYTHON_SITE_PACKAGES}/simcoon
          RUNTIME DESTINATION ${PYTHON_SITE_PACKAGES}/simcoon)

  # Install pure Python files to site-packages/simcoon/
  install(DIRECTORY ${CMAKE_SOURCE_DIR}/python-setup/simcoon/
          DESTINATION ${PYTHON_SITE_PACKAGES}/simcoon
          FILES_MATCHING PATTERN "*.py")

  # Register the package with Python's packaging metadata. cmake --install writes no
  # .dist-info, so pip and uv cannot see the conda-installed simcoon: installing a
  # package that depends on it (pip install fedoo) then pulls the PyPI wheel on top of
  # the conda build. INSTALLER=conda and no RECORD: pip and uv leave the files to conda.
  set(SIMCOON_DIST_INFO "${CMAKE_CURRENT_BINARY_DIR}/simcoon-${SIMCOON_VERSION}.dist-info")
  file(WRITE "${SIMCOON_DIST_INFO}/METADATA"
"Metadata-Version: 2.1
Name: simcoon
Version: ${SIMCOON_VERSION}
Requires-Python: >=3.10
Requires-Dist: numpy>=2.0
Requires-Dist: scipy>=1.10
")
  file(WRITE "${SIMCOON_DIST_INFO}/INSTALLER" "conda\n")
  install(DIRECTORY "${SIMCOON_DIST_INFO}"
          DESTINATION ${PYTHON_SITE_PACKAGES})

  # Note: libsimcoon is already installed to $PREFIX/lib by parent CMakeLists.txt

else()
  # Wheel: scikit-build-core handles the wheel packaging

  # Install Python extension module to wheel
  install(TARGETS _core
          DESTINATION .
          COMPONENT python)

  # Install libsimcoon shared library to wheel
  install(TARGETS simcoon
          LIBRARY DESTINATION .
            COMPONENT python
            NAMELINK_COMPONENT python
          RUNTIME DESTINATION .
            COMPONENT python)

  # Install runtime dependency DLLs on Windows
  if(WIN32 AND PYTHON_RUNTIME_DLLS)
    install(FILES ${PYTHON_RUNTIME_DLLS}
            DESTINATION .
            COMPONENT python)
    list(LENGTH PYTHON_RUNTIME_DLLS DLL_COUNT)
    message(STATUS "Python package will include ${DLL_COUNT} runtime dependency DLLs")
  endif()
endif()

# Python tests are run separately via pytest
# See: pytest simcoon-python-builder/test/ -v
