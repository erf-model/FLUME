# Montecito debris flows of 9 January 2018 (row PF-10). The case itself
# needs downloaded data and is not run here (Tests/Montecito/README.md).
# Included from Tests/CMakeLists.txt. CMAKE_CURRENT_SOURCE_DIR is Tests/.
#
# montecito_helpers: the unit tests of montecito_lib.py, with no data:
# the Rickenmann (1999) peak and triangle hydrograph, the water part
# before FLUME's bulking, the Gartner et al. (2014) shares, the drainage,
# the deposit surface, and the scores of Barnhart et al. (2021) against
# values worked by hand and four rows of their Table 2. Needs numpy; not
# registered without it.
set(montecito_dir ${CMAKE_CURRENT_SOURCE_DIR}/Montecito)

execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE montecito_numpy OUTPUT_QUIET ERROR_QUIET)
if(montecito_numpy EQUAL 0)
    add_test(NAME montecito_helpers
        COMMAND ${Python3_EXECUTABLE} ${montecito_dir}/test_montecito.py)
    set_tests_properties(montecito_helpers PROPERTIES LABELS "unit"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "montecito_helpers not registered (numpy missing)")
endif()
