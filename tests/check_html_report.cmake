# End-to-end check that `hyphy3 <method> --html` and `hyphy3 report` produce standalone reports.
# Run as: cmake -DHYPHY3=<binary> -DDATA_DIR=<benchmarks/data> -DWORK_DIR=<dir> -P check_html_report.cmake

file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")

function(run)
    execute_process(COMMAND ${ARGN} WORKING_DIRECTORY "${WORK_DIR}"
                    RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT rc EQUAL 0)
        message(FATAL_ERROR "Command failed (${rc}): ${ARGN}\n${out}\n${err}")
    endif()
endfunction()

function(check_report html tag)
    if(NOT EXISTS "${html}")
        message(FATAL_ERROR "Report not written: ${html}")
    endif()
    file(READ "${html}" content)
    # The header takes the producer chip the viewer names on load
    foreach(needle "<${tag}" "window.HyPhyFELViewer" ".hyphy-fel-container" "const payload = {"
                   "<div class=\"app-nav-meta\">" "addEventListener('data-loaded', showFormat)")
        string(FIND "${content}" "${needle}" pos)
        if(pos EQUAL -1)
            message(FATAL_ERROR "${html} is missing '${needle}'")
        endif()
    endforeach()
endfunction()

# 1. Report written as part of an analysis run (small alignment keeps the test fast)
run("${HYPHY3}" fel --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --threads 2 --no-progress --output fel.json --html fel.html)
check_report("${WORK_DIR}/fel.html" hyphy-fel-viewer)

# 2. Report from an existing result file, including the legacy Datamonkey format
run("${HYPHY3}" fel --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --threads 2 --no-progress --legacy-json --output fel.legacy.json)
run("${HYPHY3}" report fel.legacy.json)
check_report("${WORK_DIR}/fel.legacy.html" hyphy-fel-viewer)

# 3. FUBAR reports mount the neutral viewer element, from a run and from its result file
run("${HYPHY3}" fubar --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --threads 2 --no-progress --output fubar.json --html fubar.html)
check_report("${WORK_DIR}/fubar.html" hyphy-viewer)
run("${HYPHY3}" report fubar.json --html fubar.report.html)
check_report("${WORK_DIR}/fubar.report.html" hyphy-viewer)

# 4. SLAC reports mount the neutral viewer element, from a run and from its result file
run("${HYPHY3}" slac --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --samples 0 --no-progress --output slac.json --html slac.html)
check_report("${WORK_DIR}/slac.html" hyphy-viewer)
run("${HYPHY3}" report slac.json --html slac.report.html)
check_report("${WORK_DIR}/slac.report.html" hyphy-viewer)

# 5. dFEL reports mount the neutral viewer element, from a run and from its result file
run("${HYPHY3}" dfel --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --no-progress --output dfel.json --html dfel.html)
check_report("${WORK_DIR}/dfel.html" hyphy-viewer)
run("${HYPHY3}" report dfel.json --html dfel.report.html)
check_report("${WORK_DIR}/dfel.report.html" hyphy-viewer)

# 6. GARD reports mount the neutral viewer element, from a run and from its result file
#    (HRVI.nex lives with the unit-test data, not the benchmark data)
run("${HYPHY3}" gard --alignment "${CMAKE_CURRENT_LIST_DIR}/data/HRVI.nex" --max-breakpoints 1 --quiet
    --output gard.json --html gard.html)
check_report("${WORK_DIR}/gard.html" hyphy-viewer)
run("${HYPHY3}" report gard.json --html gard.report.html)
check_report("${WORK_DIR}/gard.report.html" hyphy-viewer)

# 7. aBSREL reports mount the neutral viewer element, from v3 and legacy runs
run("${HYPHY3}" absrel --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --max-rates 2 --threads 2 --no-progress --output absrel.json --html absrel.html)
check_report("${WORK_DIR}/absrel.html" hyphy-viewer)
run("${HYPHY3}" report absrel.json --html absrel.report.html)
check_report("${WORK_DIR}/absrel.report.html" hyphy-viewer)
run("${HYPHY3}" absrel --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --max-rates 2 --threads 2 --no-progress --legacy-json --output absrel.legacy.json --html absrel.legacy.html)
check_report("${WORK_DIR}/absrel.legacy.html" hyphy-viewer)

# 8. WALRUS (characterize) JSON dossiers render via hyphy3 report
run("${HYPHY3}" walrus --alignment "${DATA_DIR}/cd2_reduced.fna" --tree "${DATA_DIR}/cd2_reduced.nwk"
    --no-spr --threads 2 --quiet --no-html --output walrus.json)
run("${HYPHY3}" report walrus.json --html walrus.report.html)
if(NOT EXISTS "${WORK_DIR}/walrus.report.html")
    message(FATAL_ERROR "WALRUS report not written: ${WORK_DIR}/walrus.report.html")
endif()
file(READ "${WORK_DIR}/walrus.report.html" walrus_html)
foreach(needle "<!DOCTYPE html>" "WALRUS" "characterize")
    string(FIND "${walrus_html}" "${needle}" wpos)
    if(wpos EQUAL -1)
        message(FATAL_ERROR "walrus.report.html is missing '${needle}'")
    endif()
endforeach()

# 9. Standalone summary reports render for methods without a bespoke hyphy-eye element
file(WRITE "${WORK_DIR}/busted.json" "{\"analysis\": {\"id\": \"busted\"}, \"statistical_tests\": {\"gene_level\": {\"statistic_value\": 4.2, \"p_value\": 0.04}}}")
run("${HYPHY3}" report busted.json --html busted.html)
if(NOT EXISTS "${WORK_DIR}/busted.html")
    message(FATAL_ERROR "BUSTED standalone HTML report not written: ${WORK_DIR}/busted.html")
endif()
file(READ "${WORK_DIR}/busted.html" busted_html)
foreach(needle "<!DOCTYPE html>" "BUSTED" "const payload = {")
    string(FIND "${busted_html}" "${needle}" bpos)
    if(bpos EQUAL -1)
        message(FATAL_ERROR "busted.html is missing '${needle}'")
    endif()
endforeach()

# 10. Analyses without any viewer or summary renderer are refused with a clear error
file(WRITE "${WORK_DIR}/bgm.json" "{\"analysis\": {\"id\": \"bgm\"}}")
execute_process(COMMAND "${HYPHY3}" report bgm.json --html bgm.html WORKING_DIRECTORY "${WORK_DIR}"
                RESULT_VARIABLE rc ERROR_VARIABLE err OUTPUT_QUIET)
if(rc EQUAL 0 OR EXISTS "${WORK_DIR}/bgm.html")
    message(FATAL_ERROR "hyphy3 report should refuse results without a viewer")
endif()
string(FIND "${err}" "no HTML viewer for 'bgm'" pos)
if(pos EQUAL -1)
    message(FATAL_ERROR "Unexpected refusal message: ${err}")
endif()

message(STATUS "HTML report checks passed")
