execute_process(COMMAND "${fixtures}" RESULT_VARIABLE status)
if(NOT status STREQUAL "0")
    message(FATAL_ERROR "Could not generate comparison fixtures (${status})")
endif()

function(check_scan scan expected pattern)
    execute_process(COMMAND "${compare}" reference.h5 "${scan}.h5"
                    RESULT_VARIABLE status OUTPUT_VARIABLE report)
    if(NOT status STREQUAL expected OR (NOT expected STREQUAL "2" AND NOT report MATCHES "\"pixels\":2,")
       OR NOT report MATCHES "${pattern}")
        message(FATAL_ERROR "${scan} returned ${status} with report ${report}")
    endif()
endfunction()

# Check the reported cause as well as the exit code to distinguish input errors.
check_scan(equivalent 0 [["reference_unindexed":1,"candidate_unindexed":1]])
check_scan(missing    1 [["phase_mismatches":1]])
check_scan(rotated    1 [["disorientation_deg":{[^}]*"failures":1]])
check_scan(phase      1 [["phase_mismatches":1]])
check_scan(metric     1 [["metric_abs":{[^}]*"failures":1]])
check_scan(iq         1 [["iq_abs":{[^}]*"failures":1]])
check_scan(invalid   2 [["error":]])
