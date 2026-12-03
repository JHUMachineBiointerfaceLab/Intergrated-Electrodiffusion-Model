if (NOT DEFINED SOURCE_DIR)
    message(FATAL_ERROR "SOURCE_DIR was not provided")
endif()

if (NOT DEFINED OUTPUT_FILE)
    message(FATAL_ERROR "OUTPUT_FILE was not provided")
endif()

set(GIT_COMMIT_SHA "unknown")
set(GIT_DIRTY false)

if (DEFINED GIT_EXECUTABLE AND EXISTS "${GIT_EXECUTABLE}")
    execute_process(
        COMMAND "${GIT_EXECUTABLE}" rev-parse --verify HEAD
        WORKING_DIRECTORY "${SOURCE_DIR}"
        OUTPUT_VARIABLE GIT_COMMIT_OUTPUT
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
        RESULT_VARIABLE GIT_COMMIT_RESULT
    )

    if (GIT_COMMIT_RESULT EQUAL 0)
        set(GIT_COMMIT_SHA "${GIT_COMMIT_OUTPUT}")

        execute_process(
            COMMAND "${GIT_EXECUTABLE}" status --porcelain --untracked-files=no
            WORKING_DIRECTORY "${SOURCE_DIR}"
            OUTPUT_VARIABLE GIT_STATUS_OUTPUT
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
            RESULT_VARIABLE GIT_STATUS_RESULT
        )

        if (NOT GIT_STATUS_OUTPUT STREQUAL "")
            message("GIT IS DIRTY")
            message("${GIT_STATUS_OUTPUT}")
            set(GIT_DIRTY true)
        endif()
    endif()
endif()

set(GIT_INFO_HEADER 
"#ifndef __GIT_INFO_H__

#include <string_view>

namespace GitInfo
{

    inline constexpr std::string_view git_commit_sha = \"${GIT_COMMIT_SHA}\";
    inline constexpr bool git_dirty = ${GIT_DIRTY};

    inline constexpr std::string_view git_state = git_dirty ? \"dirty\" : \"clean\";

}

#endif // __GIT_INFO_H__
")

get_filename_component(OUTPUT_DIRECTORY "${OUTPUT_FILE}" DIRECTORY)
file(MAKE_DIRECTORY "${OUTPUT_DIRECTORY}")

set(WRITE_HEADER true)
if (EXISTS "${OUTPUT_FILE}")
    file(READ "${OUTPUT_FILE}" EXISTING_HEADER)

    if (EXISTING_HEADER STREQUAL GIT_INFO_HEADER)
        set(WRITE_HEADER false)
    endif()
endif()

if (WRITE_HEADER)
    file(WRITE "${OUTPUT_FILE}" "${GIT_INFO_HEADER}")
endif()
