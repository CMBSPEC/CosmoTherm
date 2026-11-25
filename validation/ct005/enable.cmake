# Include with -DCMAKE_PROJECT_INCLUDE=/absolute/path/to/validation/ct005/enable.cmake.
function(add_ct005_check)
    get_filename_component(check_dir "${CMAKE_PROJECT_INCLUDE}" DIRECTORY)
    add_executable(ct005_native_check "${check_dir}/native_emission.cpp")
    target_link_libraries(ct005_native_check PRIVATE cosmotherm_lib)
endfunction()
cmake_language(DEFER CALL add_ct005_check)
