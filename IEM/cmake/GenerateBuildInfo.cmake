include_guard(GLOBAL)

function(generate_build_info)
    set(options)
    set(oneValueArgs OUTPUT_DIR CI_BUILD_ID)
    cmake_parse_arguments(
        BUILD_INFO
        "${options}"
        "${oneValueArgs}"
        ""
        ${ARGN}
    )

    if (NOT BUILD_INFO_OUTPUT_DIR)
        set(BUILD_INFO_OUTPUT_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
    endif()

    if (BUILD_INFO_CI_BUILD_ID)
        set(CI_BUILD_ID BUILD_INFO_CI_BUILD_ID)
    elseif(DEFINED ENV{GITHUB_RUN_ID})
        set(CI_BUILD_ID "$ENV{GITHUB_RUN_ID}")
    elseif(DEFINED ENV{CI_PIPELINE_ID})
        set(CI_BUILD_ID "$ENV{CI_PIPELINE_ID}")
    elseif(DEFINED ENV{BUILD_BUILDID})
        set(CI_BUILD_ID "$ENV{BUILD_BUILDID}")
    elseif(DEFINED ENV{BUILD_NUMBER})
        set(CI_BUILD_ID "$ENV{BUILD_NUMBER}")
    else()
        set(CI_BUILD_ID "local")
    endif()

    string(
        TIMESTAMP
        BUILD_TIMESTAMP_UTC
        "%Y-%m-%dT%H:%M:%SZ"
        UTC
    )

    set(BUILD_INFO_CONTENT
"#ifndef __BUILD_INFO_H__

#include <string_view>

namespace BuildInfo
{
    inline constexpr std::string_view timestamp_utc = \"${BUILD_TIMESTAMP_UTC}\";
    inline constexpr std::string_view compiler_id = \"${CMAKE_CXX_COMPILER_ID}\";
    inline constexpr std::string_view compiler_version = \"${CMAKE_CXX_COMPILER_VERSION}\";
    inline constexpr std::string_view target_os = \"${CMAKE_SYSTEM_NAME}\";
    inline constexpr std::string_view target_arch = \"${CMAKE_SYSTEM_PROCESSOR}\";
    inline constexpr std::string_view configuration = \"$<CONFIG>\";
    inline constexpr std::string_view ci_build_id = \"${CI_BUILD_ID}\";
}

#endif // __BUILD_INFO_H__
")

    file(GENERATE OUTPUT "${BUILD_INFO_OUTPUT_DIR}/$<CONFIG>/BuildInfo.h" CONTENT "${BUILD_INFO_CONTENT}")

    set(BUILD_INFO_INCLUDE_DIR "${BUILD_INFO_OUTPUT_DIR}/$<CONFIG>" PARENT_SCOPE)

endfunction()