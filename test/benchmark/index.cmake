execute_process(COMMAND "${fixtures}" --index RESULT_VARIABLE status)
if(NOT status STREQUAL "0")
    message(FATAL_ERROR "Could not generate the indexing test input (${status})")
endif()

# A previous success must never mask a missing output.
set(outputs "indexed scan.h5" "indexed scan.ang" ipf.png quality.png)
file(REMOVE ${outputs})
set(input index.nml)
if(autoThreads)
    # Force a single batch so the automatic worker limit is deterministic.
    file(READ index.nml settings)
    string(REGEX REPLACE "nthread *= *[0-9]+" "nthread = 0" settings "${settings}")
    string(REGEX REPLACE "batchsize *= *[0-9]+" "batchsize = 6" settings "${settings}")
    set(input auto.nml)
    file(WRITE "${input}" "${settings}")
endif()
execute_process(COMMAND "${indexer}" "${input}" RESULT_VARIABLE status
                OUTPUT_VARIABLE log ERROR_VARIABLE errors)
file(WRITE index.log "${log}\n${errors}")
if(NOT status STREQUAL "0" OR NOT log MATCHES "Pattern SHT precision *: double")
    message(FATAL_ERROR "Double-precision indexing failed (${status})\n${log}\n${errors}")
endif()
if(autoThreads AND NOT log MATCHES "Thread Count *: 1[\r\n]")
    message(FATAL_ERROR "Expected a single worker for a single batch\n${log}")
endif()
if(limitMemory AND (NOT log MATCHES "Thread Count *: 1[\r\n]" OR log MATCHES "Worker CPU mask"
                    OR NOT errors MATCHES "using 1 of 2 threads"))
    message(FATAL_ERROR "Expected one worker without an affinity mask under the CPU memory limit\n${log}\n${errors}")
endif()
# The bandwidth-32 fixture needs 3,048,192 bytes per worker on its 63-point grid.
if(limitMemory AND NOT errors MATCHES "each CPU search needs 3[.]0 MB")
    message(FATAL_ERROR "Expected the per-worker estimate in megabytes\n${errors}")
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
