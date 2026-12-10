# Verify that every subcommand advertised by `hyphy3 --help` has a matching
# standalone executable (when HYPHY3_STANDALONE_SYMLINKS=OFF) or symlink alias,
# and that argv[0] dispatch uses only the executable basename.

if(NOT HYPHY3 OR NOT EXISTS "${HYPHY3}")
    message(FATAL_ERROR "Missing hyphy3 binary: ${HYPHY3}")
endif()

execute_process(
    COMMAND "${HYPHY3}" --help
    RESULT_VARIABLE _help_rc
    OUTPUT_VARIABLE _help_out
    ERROR_VARIABLE _help_err
)
if(NOT _help_rc EQUAL 0)
    message(FATAL_ERROR "hyphy3 --help failed (${_help_rc}): ${_help_err}")
endif()

string(ASCII 27 _esc)
string(REGEX REPLACE "${_esc}\\[[0-9;]*m" "" _help_clean "${_help_out}")
string(REPLACE ";" " " _help_no_semi "${_help_clean}")
string(REPLACE "\r\n" "\n" _help_no_semi "${_help_no_semi}")
string(REPLACE "\n" ";" _help_lines "${_help_no_semi}")

set(_in_subcommands FALSE)
set(_advertised "")
foreach(_line IN LISTS _help_lines)
    if(_line MATCHES "^(Unified Joint Alignment[^:]*|Available Analyses|ESM-2 Informed Selection Suite|Reports):")
        set(_in_subcommands TRUE)
    elseif(_line MATCHES "^(General Options|Examples):")
        set(_in_subcommands FALSE)
    elseif(_in_subcommands AND _line MATCHES "^  ([a-z][a-z0-9-]*)  +")
        list(APPEND _advertised "${CMAKE_MATCH_1}")
    endif()
endforeach()

list(LENGTH _advertised _num_advertised)
if(_num_advertised LESS 20)
    message(FATAL_ERROR "Failed to parse subcommands from `hyphy3 --help` (parsed ${_num_advertised}):\n${_help_clean}")
endif()

string(REPLACE "," ";" _aliases "${SUBCOMMAND_ALIASES}")
list(LENGTH _aliases _num_aliases)
if(_num_aliases EQUAL 0)
    message(FATAL_ERROR "SUBCOMMAND_ALIASES is empty")
endif()

# Every subcommand advertised by `hyphy3 --help` must be in SUBCOMMAND_ALIASES,
# and SUBCOMMAND_ALIASES may only contain advertised subcommands plus back-compat `characterize`.
foreach(_cmd IN LISTS _advertised)
    if(NOT "${_cmd}" IN_LIST _aliases)
        message(FATAL_ERROR "Subcommand '${_cmd}' advertised in `hyphy3 --help` is missing from CMake subcommand list (${SUBCOMMAND_ALIASES})")
    endif()
endforeach()

set(_expected_all ${_advertised} characterize)
list(REMOVE_DUPLICATES _expected_all)
foreach(_alias IN LISTS _aliases)
    if(NOT "${_alias}" IN_LIST _expected_all)
        message(FATAL_ERROR "Unexpected alias '${_alias}' in CMake subcommand list not advertised in `hyphy3 --help`")
    endif()
endforeach()

function(_check_banner_behavior _cmd _out _context)
    if(_cmd STREQUAL "report")
        string(FIND "${_out}" "Supported analyses:" _pos)
        if(_pos EQUAL -1)
            message(FATAL_ERROR "${_context}: report --help missing 'Supported analyses:'")
        endif()
        return()
    endif()

    string(FIND "${_out}" "Usage:" _usage_pos)
    if(_usage_pos GREATER 0)
        string(SUBSTRING "${_out}" 0 ${_usage_pos} _header)
    else()
        set(_header "${_out}")
    endif()

    if(_cmd STREQUAL "busted-ph")
        string(FIND "${_header}" "BUSTED-PH" _pos)
        if(_pos EQUAL -1)
            message(FATAL_ERROR "${_context}: busted-ph --help did not display BUSTED-PH banner")
        endif()
    elseif(_cmd STREQUAL "busted")
        string(FIND "${_header}" "BUSTED-PH" _ph_pos)
        string(FIND "${_header}" "ESM-BUSTED" _esm_pos)
        if(NOT _ph_pos EQUAL -1 OR NOT _esm_pos EQUAL -1)
            message(FATAL_ERROR "${_context}: busted --help leaked BUSTED-PH or ESM-BUSTED banner")
        endif()
    elseif(_cmd MATCHES "^esm-(.+)$")
        string(TOUPPER "${CMAKE_MATCH_1}" _upper_name)
        set(_expected_banner "ESM-${_upper_name}")
        string(FIND "${_header}" "${_expected_banner}" _pos)
        if(_pos EQUAL -1)
            message(FATAL_ERROR "${_context}: ${_cmd} --help did not display '${_expected_banner}' banner")
        endif()
    elseif(_cmd MATCHES "^(fel|meme|relax|contrast-fel)$")
        string(TOUPPER "${_cmd}" _upper_name)
        set(_forbidden_banner "ESM-${_upper_name}")
        string(FIND "${_header}" "${_forbidden_banner}" _pos)
        if(NOT _pos EQUAL -1)
            message(FATAL_ERROR "${_context}: ${_cmd} --help leaked '${_forbidden_banner}' banner")
        endif()
    endif()
endfunction()

if(NOT STANDALONE_SYMLINKS)
    foreach(_alias IN LISTS _aliases)
        set(_exe "${BIN_DIR}/hyphy3-${_alias}${EXE_EXT}")
        if(NOT EXISTS "${_exe}")
            message(FATAL_ERROR "Missing standalone executable: ${_exe}")
        endif()
        execute_process(
            COMMAND "${_exe}" --help
            RESULT_VARIABLE _rc
            OUTPUT_VARIABLE _out
            ERROR_VARIABLE _err
        )
        if(NOT _rc EQUAL 0)
            message(FATAL_ERROR "${_exe} --help failed (${_rc}): ${_err}")
        endif()
        string(REGEX REPLACE "${_esc}\\[[0-9;]*m" "" _out_clean "${_out}")
        _check_banner_behavior("${_alias}" "${_out_clean}" "standalone ${_exe}")
    endforeach()
endif()

if(NOT WIN32)
    file(REMOVE_RECURSE "${WORK_DIR}")
    set(_tricky_dir "${WORK_DIR}/esm-fel-busted-ph-dir")
    file(MAKE_DIRECTORY "${_tricky_dir}")
    foreach(_alias IN LISTS _aliases)
        set(_link "${_tricky_dir}/hyphy3-${_alias}")
        execute_process(
            COMMAND "${CMAKE_COMMAND}" -E create_symlink "${HYPHY3}" "${_link}"
            RESULT_VARIABLE _ln_rc
        )
        if(NOT _ln_rc EQUAL 0)
            message(FATAL_ERROR "Failed to create test symlink ${_link} -> ${HYPHY3}")
        endif()
        execute_process(
            COMMAND "${_link}" --help
            RESULT_VARIABLE _rc
            OUTPUT_VARIABLE _out
            ERROR_VARIABLE _err
        )
        if(NOT _rc EQUAL 0)
            message(FATAL_ERROR "Symlink ${_link} --help failed (${_rc}): ${_err}")
        endif()
        string(REGEX REPLACE "${_esc}\\[[0-9;]*m" "" _out_clean "${_out}")
        _check_banner_behavior("${_alias}" "${_out_clean}" "symlink ${_link}")
    endforeach()
endif()

message(STATUS "Standalone/symlink subcommand parity checks passed (${_num_aliases} aliases)")
