cmake_minimum_required(VERSION 3.25)
project(IEM)

option(ENABLE_ASAN "Enable AddressSanitizer" OFF)

# Set and force C++20
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Disable compiler-specific extensions (may not be portable)
set(CMAKE_CXX_EXTENSIONS OFF)

# Generate the GitInfo.h file
find_package(Git REQUIRED)
set(GENERATED_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")
set(GIT_INFO_FILEPATH "${GENERATED_DIRECTORY}/GitInfo.h")
set(GIT_EXECUTABLE_ARG "${GIT_EXECUTABLE}")
add_custom_target(generate_git_info
    COMMAND
        "${CMAKE_COMMAND}"
        "-DSOURCE_DIR=${GENERATED_DIRECTORY}"
        "-DOUTPUT_FILE=${GIT_INFO_FILEPATH}"
        "-DGIT_EXECUTABLE=${GIT_EXECUTABLE_ARG}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/GenerateGitInfo.cmake"
    BYPRODUCTS
        "${GIT_INFO_FILEPATH}"
    VERBATIM
)


# add_executable(IEM main.cpp)
add_subdirectory(app)
add_subdirectory(src)
add_subdirectory(cli)

add_dependencies(IEM generate_git_info)
target_include_directories(IEM PRIVATE "${GENERATED_DIRECTORY}")

# Generate the BuildInfo.h file
include(cmake/GenerateBuildInfo.cmake)
generate_build_info(OUTPUT_DIR "${GENERATED_DIRECTORY}")
target_include_directories(IEM PRIVATE "${BUILD_INFO_INCLUDE_DIR}")

include(GNUInstallDirs)
set(FM_INSTALL_DATADIR
    "${CMAKE_INSTALL_DATADIR}/${PROJECT_NAME}"
)
install(
    TARGETS IEM iem-dump-chkpt
    RUNTIME
        DESTINATION "${CMAKE_INSTALL_BINDIR}"
        COMPONENT Runtime
)
install(
    FILES
        "${PROJECT_SOURCE_DIR}/README.md"
    DESTINATION
        "${FM_INSTALL_DATADIR}"
    COMPONENT Runtime
)
install(
    DIRECTORY
        "${PROJECT_SOURCE_DIR}/install-demo"
    DESTINATION
        "${FM_INSTALL_DATADIR}"
    COMPONENT Runtime
)
