execute_process(COMMAND "${fixtures}" --index RESULT_VARIABLE status)
if(NOT status STREQUAL "0")
    message(FATAL_ERROR "Could not generate the indexing test input (${status})")
endif()

# A previous success must never mask a missing output.
set(outputs "indexed scan.h5" "indexed scan.ang" ipf.png quality.png)
file(REMOVE ${outputs})
execute_process(COMMAND "${indexer}" index.nml RESULT_VARIABLE status
                OUTPUT_VARIABLE log ERROR_VARIABLE errors)
file(WRITE index.log "${log}\n${errors}")
if(NOT status STREQUAL "0" OR NOT log MATCHES "Pattern SHT precision *: double")
    message(FATAL_ERROR "Double-precision indexing failed (${status})\n${log}\n${errors}")
endif()
if(NOT log MATCHES "CPU refinement *: (portable|AVX2|AVX-512)" OR
   ("$ENV{EMSPHINX_REFINE_CPU}" STREQUAL "portable" AND NOT log MATCHES "CPU refinement *: portable") OR
   ("$ENV{EMSPHINX_REFINE_CPU}" STREQUAL "avx2" AND log MATCHES "CPU refinement *: AVX-512"))
    message(FATAL_ERROR "Unexpected CPU refinement selection\n${log}")
endif()
if(gpu AND (NOT "${log}${errors}" MATCHES "GPU cross-correlation assembly path active"
            OR "${log}${errors}" MATCHES "falling back to FFTW|assembly disabled|GPU pattern pipeline unavailable"))
    message(FATAL_ERROR "GPU correlation did not complete\n${log}\n${errors}")
endif()
if(metal AND gpu AND (NOT errors MATCHES "assembly path active [(]Metal[)]" OR
                      NOT log MATCHES "GPU batch searches *: 6[\r\n]"))
    message(FATAL_ERROR "Expected six Metal searches\n${log}\n${errors}")
endif()
if(metal AND NOT gpu AND (errors MATCHES "assembly path active" OR
                          NOT log MATCHES "GPU batch searches *: 0[\r\n]"))
    message(FATAL_ERROR "Expected CPU indexing\n${log}\n${errors}")
endif()
foreach(output IN LISTS outputs)
    file(SIZE "${output}" bytes)
    if(bytes EQUAL 0)
        message(FATAL_ERROR "Empty indexing output ${output}")
    endif()
endforeach()
if(NOT EXISTS "cache/fftw.wisdom")
    message(FATAL_ERROR "Missing FFTW cache in the test directory")
endif()

execute_process(COMMAND "${compare}" reference.h5 "indexed scan.h5"
                RESULT_VARIABLE status OUTPUT_VARIABLE report)
file(WRITE comparison.json "${report}")
if(NOT status STREQUAL "0" OR NOT report MATCHES "\"pixels\":6,")
    message(FATAL_ERROR "Indexing regression (${status})\n${report}")
endif()
