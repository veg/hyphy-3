# Bundles the HTML results viewer (viz/fel-viewer) into a C++ header so hyphy3 can write
# self-contained HTML reports without Node, Python or any files next to the binary.
#
# Run in script mode:
#   cmake -DVIEWER_DIR=<viz/fel-viewer> -DOUTPUT=<header> [-DSTAMP=<file>] -P EmbedViewer.cmake
#
# The viewer is plain ES modules with only static, relative, named imports. Bundling is
# therefore: resolve imports depth-first from src/index.js, emit each module once in
# dependency order, drop the import lines and `export` keywords, and wrap everything in
# one function scope that publishes the entry module's exports as window.HyPhyFELViewer
# (the same global the former UMD build exposed) and under the neutral window.HyPhyViewer.
# The Ohmic viewer (viz/ohmic-viewer) is bundled the same way as window.HyPhyOhmicViewer.

cmake_minimum_required(VERSION 3.20)

if(NOT VIEWER_DIR OR NOT OUTPUT)
    message(FATAL_ERROR "EmbedViewer.cmake needs -DVIEWER_DIR=... and -DOUTPUT=...")
endif()

# global_names: the window properties that receive the entry module's exports
function(_bundle_viewer viewer_dir global_names js_out_var css_out_var n_modules_out_var)
    set(_ordered "")
    set(_visiting "")

    function(_visit module_path)
        get_filename_component(module_path "${module_path}" REALPATH)
        if(module_path IN_LIST _ordered)
            return()
        endif()
        if(module_path IN_LIST _visiting)
            message(FATAL_ERROR "Circular import involving ${module_path}")
        endif()
        list(APPEND _visiting "${module_path}")
        set(_visiting "${_visiting}" PARENT_SCOPE)

        if(NOT EXISTS "${module_path}")
            message(FATAL_ERROR "Viewer module not found: ${module_path}")
        endif()
        file(STRINGS "${module_path}" _imports REGEX "^import ")
        get_filename_component(_dir "${module_path}" DIRECTORY)
        foreach(_line IN LISTS _imports)
            if(_line MATCHES "\\.css'")
                continue()
            endif()
            if(NOT _line MATCHES "from '(\\./|\\.\\./)[^']+\\.js'")
                message(FATAL_ERROR "Unsupported import in ${module_path}: ${_line}\n"
                                    "Only static named imports of relative .js modules can be embedded.")
            endif()
            string(REGEX REPLACE "^.*from '([^']+)'.*$" "\\1" _rel "${_line}")
            _visit("${_dir}/${_rel}")
            set(_ordered "${_ordered}" PARENT_SCOPE)
        endforeach()

        list(APPEND _ordered "${module_path}")
        set(_ordered "${_ordered}" PARENT_SCOPE)
    endfunction()

    set(_entry "${viewer_dir}/src/index.js")
    _visit("${_entry}")

    # Names exported by the entry module become the public API
    file(STRINGS "${_entry}" _entry_exports REGEX "^export (class|function|const|let) ")
    set(_api "")
    foreach(_line IN LISTS _entry_exports)
        string(REGEX REPLACE "^export (class|function|const|let) ([A-Za-z_$][A-Za-z0-9_$]*).*$" "\\2" _name "${_line}")
        list(APPEND _api "${_name}")
    endforeach()
    list(JOIN _api ", " _api_list)

    # All modules share one scope after bundling, so top-level names must be unique across modules
    set(_declared "")
    foreach(_module IN LISTS _ordered)
        file(STRINGS "${_module}" _decls REGEX "^(export )?(async )?(class|function|const|let|var) [A-Za-z_$][A-Za-z0-9_$]*")
        foreach(_decl IN LISTS _decls)
            string(REGEX REPLACE "^(export )?(async )?(class|function|const|let|var) ([A-Za-z_$][A-Za-z0-9_$]*).*$" "\\4" _name "${_decl}")
            if(_name IN_LIST _declared)
                message(FATAL_ERROR "Top-level name '${_name}' is declared in more than one viewer module "
                                    "(again in ${_module}). Bundled modules share one scope; rename one of them.")
            endif()
            list(APPEND _declared "${_name}")
        endforeach()
    endforeach()

    set(_js "(function () {\n'use strict';\n")
    foreach(_module IN LISTS _ordered)
        file(READ "${_module}" _src)
        file(RELATIVE_PATH _rel "${viewer_dir}" "${_module}")
        # Drop import statements (one per line in this codebase) and strip `export` keywords
        string(REGEX REPLACE "(^|\n)import [^\n]*" "\\1" _src "${_src}")
        string(REGEX REPLACE "(^|\n)export (class|function|const|let|async function) " "\\1\\2 " _src "${_src}")
        string(REGEX REPLACE "(^|\n)export \\{[^}]*\\};?" "\\1" _src "${_src}")
        if(_src MATCHES "(^|\n)export ")
            message(FATAL_ERROR "Unsupported export form in ${_module}; use `export class|function|const|let`.")
        endif()
        string(APPEND _js "\n// ---- ${_rel} ----\n${_src}\n")
    endforeach()
    set(_targets "")
    foreach(_global IN LISTS global_names)
        string(APPEND _targets "window.${_global} = ")
    endforeach()
    string(APPEND _js "\n${_targets}{ ${_api_list} };\n})();\n")

    # Stylesheets are linked from the dev page rather than imported, so embed them all
    file(GLOB _css_files "${viewer_dir}/src/styles/*.css")
    list(SORT _css_files)
    set(_css "")
    foreach(_file IN LISTS _css_files)
        file(READ "${_file}" _content)
        string(APPEND _css "${_content}\n")
    endforeach()

    list(LENGTH _ordered _n_mod)
    set(${js_out_var} "${_js}" PARENT_SCOPE)
    set(${css_out_var} "${_css}" PARENT_SCOPE)
    set(${n_modules_out_var} "${_n_mod}" PARENT_SCOPE)
endfunction()

_bundle_viewer("${VIEWER_DIR}" "HyPhyFELViewer;HyPhyViewer" _js _css _n_modules)

if(OHMIC_VIEWER_DIR AND EXISTS "${OHMIC_VIEWER_DIR}/src/index.js")
    _bundle_viewer("${OHMIC_VIEWER_DIR}" "HyPhyOhmicViewer" _ohmic_js _ohmic_css _n_ohmic_modules)
else()
    set(_ohmic_js "")
    set(_ohmic_css "")
    set(_n_ohmic_modules 0)
endif()

# Emit as chunks of raw string literals: some compilers cap a single literal at 64 KB
set(_delim "HYV3")
foreach(_text IN ITEMS _js _css _ohmic_js _ohmic_css)
    string(FIND "${${_text}}" ")${_delim}\"" _clash)
    if(NOT _clash EQUAL -1)
        message(FATAL_ERROR "Viewer source contains the raw-string delimiter )${_delim}\"")
    endif()
endforeach()

function(_chunks text out_var)
    string(LENGTH "${text}" _len)
    set(_pos 0)
    set(_result "")
    while(_pos LESS _len)
        string(SUBSTRING "${text}" ${_pos} 16000 _piece)
        string(APPEND _result "    R\"${_delim}(${_piece})${_delim}\",\n")
        math(EXPR _pos "${_pos} + 16000")
    endwhile()
    set(${out_var} "${_result}" PARENT_SCOPE)
endfunction()

_chunks("${_js}" _js_chunks)
_chunks("${_css}" _css_chunks)
_chunks("${_ohmic_js}" _ohmic_js_chunks)
_chunks("${_ohmic_css}" _ohmic_css_chunks)

if(OUTPUT_CPP)
    get_filename_component(_cpp_dir "${OUTPUT_CPP}" DIRECTORY)
    file(MAKE_DIRECTORY "${_cpp_dir}")

    set(_header "// Generated by cmake/EmbedViewer.cmake from viz/fel-viewer and viz/ohmic-viewer. Do not edit.
#pragma once

#include <string>

namespace hyphy::report::assets {

// ${_n_modules} modules from viz/fel-viewer/src, bundled in dependency order
const std::string& viewer_js();
const std::string& viewer_css();

// ${_n_ohmic_modules} modules from viz/ohmic-viewer/src, bundled in dependency order
const std::string& ohmic_viewer_js();
const std::string& ohmic_viewer_css();

}  // namespace hyphy::report::assets
")

    set(_cpp "// Generated by cmake/EmbedViewer.cmake from viz/fel-viewer and viz/ohmic-viewer. Do not edit.
#include \"hyphy/report/viewer_assets.hpp\"

namespace hyphy::report::assets {

const std::string& viewer_js() {
    static const char* const chunks[] = {
${_js_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

const std::string& viewer_css() {
    static const char* const chunks[] = {
${_css_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

const std::string& ohmic_viewer_js() {
    static const char* const chunks[] = {
${_ohmic_js_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

const std::string& ohmic_viewer_css() {
    static const char* const chunks[] = {
${_ohmic_css_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

}  // namespace hyphy::report::assets
")

    # Rewrite only when content changes so dependent targets don't rebuild needlessly
    set(_hdr_changed TRUE)
    if(EXISTS "${OUTPUT}")
        file(READ "${OUTPUT}" _old_hdr)
        if(_old_hdr STREQUAL _header)
            set(_hdr_changed FALSE)
        endif()
    endif()
    if(_hdr_changed)
        file(WRITE "${OUTPUT}" "${_header}")
    endif()

    set(_cpp_changed TRUE)
    if(EXISTS "${OUTPUT_CPP}")
        file(READ "${OUTPUT_CPP}" _old_cpp)
        if(_old_cpp STREQUAL _cpp)
            set(_cpp_changed FALSE)
        endif()
    endif()
    if(_cpp_changed)
        file(WRITE "${OUTPUT_CPP}" "${_cpp}")
        message(STATUS "Embedded ${_n_modules} results viewer modules and ${_n_ohmic_modules} Ohmic viewer modules into ${OUTPUT_CPP}")
    endif()
else()
    set(_header "// Generated by cmake/EmbedViewer.cmake from viz/fel-viewer and viz/ohmic-viewer. Do not edit.
#pragma once

#include <string>

namespace hyphy::report::assets {

// ${_n_modules} modules from viz/fel-viewer/src, bundled in dependency order
inline const std::string& viewer_js() {
    static const char* const chunks[] = {
${_js_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

inline const std::string& viewer_css() {
    static const char* const chunks[] = {
${_css_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

// ${_n_ohmic_modules} modules from viz/ohmic-viewer/src, bundled in dependency order
inline const std::string& ohmic_viewer_js() {
    static const char* const chunks[] = {
${_ohmic_js_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

inline const std::string& ohmic_viewer_css() {
    static const char* const chunks[] = {
${_ohmic_css_chunks}        \"\"
    };
    static const std::string joined = [] {
        std::string s;
        for (const char* c : chunks) s += c;
        return s;
    }();
    return joined;
}

}  // namespace hyphy::report::assets
")

    # Rewrite the header only when its content changes, so dependent targets don't rebuild needlessly;
    # the stamp file (the build rule's real output) is always refreshed.
    set(_changed TRUE)
    if(EXISTS "${OUTPUT}")
        file(READ "${OUTPUT}" _old)
        if(_old STREQUAL _header)
            set(_changed FALSE)
        endif()
    endif()
    if(_changed)
        file(WRITE "${OUTPUT}" "${_header}")
        message(STATUS "Embedded ${_n_modules} results viewer modules and ${_n_ohmic_modules} Ohmic viewer modules into ${OUTPUT}")
    endif()
endif()
if(STAMP)
    file(TOUCH "${STAMP}")
endif()
