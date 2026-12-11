cmake_minimum_required (VERSION 3.25)

project (calculisto_h2o
    VERSION 0.1.0
    DESCRIPTION "Models of the properties of water"
    LANGUAGES CXX
)

include (GNUInstallDirs)

# The library: header-only.
add_library (calculisto_h2o INTERFACE)
add_library (calculisto::h2o ALIAS calculisto_h2o)
set_target_properties (calculisto_h2o PROPERTIES
    EXPORT_NAME h2o
)
target_include_directories (calculisto_h2o INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_features (calculisto_h2o INTERFACE cxx_std_20)

# Installation, for use with find_package (calculisto_h2o): by default only
# when this is the main project, not when it is used by another one
# (add_subdirectory, FetchContent).
option (CALCULISTO_H2O_INSTALL
    "Generate the installation rules"
    ${PROJECT_IS_TOP_LEVEL}
)

# root_finding: the installed one if its version is compatible, otherwise
# downloaded, and then installed with h2o, which needs it.
set (CALCULISTO_ROOT_FINDING_INSTALL ${CALCULISTO_H2O_INSTALL})
include (FetchContent)
FetchContent_Declare (calculisto_root_finding
    GIT_REPOSITORY https://github.com/calculisto/root_finding.git
    GIT_TAG        0.2.0
    GIT_SHALLOW    TRUE
    FIND_PACKAGE_ARGS 0.2
)
FetchContent_MakeAvailable (calculisto_root_finding)
target_link_libraries (calculisto_h2o INTERFACE
    calculisto::root_finding
)

if (CALCULISTO_H2O_INSTALL)
    include (CMakePackageConfigHelpers)
    # Header-only, so independent of the architecture: under share/.
    set (config_directory "${CMAKE_INSTALL_DATADIR}/cmake/calculisto_h2o")
    install (TARGETS calculisto_h2o EXPORT calculisto_h2o_targets)
    install (DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install (EXPORT calculisto_h2o_targets
        NAMESPACE calculisto::
        FILE calculisto_h2oTargets.cmake
        DESTINATION "${config_directory}"
    )
    configure_package_config_file (
        cmake/calculisto_h2oConfig.cmake.in
        "${PROJECT_BINARY_DIR}/calculisto_h2oConfig.cmake"
        INSTALL_DESTINATION "${config_directory}"
    )
    # Version 0.x: a new minor version may break the API.
    write_basic_package_version_file (
        "${PROJECT_BINARY_DIR}/calculisto_h2oConfigVersion.cmake"
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT
    )
    install (FILES
        "${PROJECT_BINARY_DIR}/calculisto_h2oConfig.cmake"
        "${PROJECT_BINARY_DIR}/calculisto_h2oConfigVersion.cmake"
        DESTINATION "${config_directory}"
    )
endif ()

# The tests, only when this is the main project.
if (PROJECT_IS_TOP_LEVEL)
    include (CTest)
    if (BUILD_TESTING)
        add_subdirectory (tests)
    endif ()
endif ()
