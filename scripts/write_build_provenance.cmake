set(revision "unknown")
set(worktree "unknown")
 # ------------ writing build provenance to output file ------------ #
if(GIT_EXECUTABLE AND EXISTS "${SOURCE_DIR}/.git")
    execute_process(
        COMMAND "${GIT_EXECUTABLE}" --no-optional-locks -C "${SOURCE_DIR}" rev-parse --verify HEAD
        OUTPUT_VARIABLE git_revision OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE revision_result ERROR_QUIET)
    if(revision_result EQUAL 0 AND git_revision MATCHES "^[0-9a-f]+$")
        set(revision "${git_revision}")
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" --no-optional-locks -C "${SOURCE_DIR}"
                    status --porcelain --untracked-files=normal
            OUTPUT_VARIABLE git_status OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE status_result ERROR_QUIET)
        if(status_result EQUAL 0)
            if(git_status STREQUAL "") # this broke 3 times during the latest round of development. I don't like this approach, but it'll work for now.
                set(worktree "clean")
            else()
                set(worktree "dirty")
            endif()
        endif()
    endif()
endif()
# ------------ setter for build provenance content ------------ #
set(content "#pragma once\n#define AETHERION_GIT_REVISION \"${revision}\"\n#define AETHERION_GIT_STATE \"${worktree}\"\n")
set(previous "")
if(EXISTS "${OUTPUT_FILE}")
    file(READ "${OUTPUT_FILE}" previous)
endif()
if(NOT content STREQUAL previous)
    get_filename_component(output_dir "${OUTPUT_FILE}" DIRECTORY)
    file(MAKE_DIRECTORY "${output_dir}")
    file(WRITE "${OUTPUT_FILE}" "${content}")
endif()
