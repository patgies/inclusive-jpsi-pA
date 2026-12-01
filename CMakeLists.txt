cmake_minimum_required(VERSION 3.10)
project(inclusive_jpsi_pA CXX C)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(GSL REQUIRED)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

# Dipole amplitude library shared by both channels (BK data files, interpolation, S(r), S_k)
add_library(amplitude STATIC
    lib/amplitudelib.cpp
    lib/datafile.cpp
    lib/interpolation.cpp
    lib/tools.cpp
    lib/fourier.c
)
target_include_directories(amplitude PUBLIC lib)
target_link_libraries(amplitude PUBLIC GSL::gsl GSL::gslcblas)

# Prebuilt Cuba library (used by the color-singlet channel)
add_library(cuba STATIC IMPORTED)
set_target_properties(cuba PROPERTIES
    IMPORTED_LOCATION ${CMAKE_SOURCE_DIR}/cuba/lib/libcuba.a
    INTERFACE_INCLUDE_DIRECTORIES ${CMAKE_SOURCE_DIR}/cuba/include
)

# Color-singlet channel (Cuba Vegas or Suave)
add_executable(jpsi_singlet
    color_singlet/main.cpp
    color_singlet/integrand.cpp
)
target_include_directories(jpsi_singlet PRIVATE color_singlet)
target_link_libraries(jpsi_singlet PRIVATE amplitude cuba m)
# libcuba.a is prebuilt without -fPIE, so link a non-PIE executable
set_target_properties(jpsi_singlet PROPERTIES LINK_FLAGS "-no-pie")

# Color-octet channel (dipoles in momentum space, GSL VEGAS)
add_executable(jpsi_octet
    color_octet/main.cpp
    color_octet/dipoles.cpp
)
target_include_directories(jpsi_octet PRIVATE color_octet)
target_link_libraries(jpsi_octet PRIVATE amplitude)

# Open c cbar pairs, large Nc (Fujii-Watanabe), for the Lindblad regeneration input
add_executable(ccbar_open
    open_charm/main.cpp
    open_charm/integrand.cpp
)
target_include_directories(ccbar_open PRIVATE open_charm)
target_link_libraries(ccbar_open PRIVATE amplitude)

# k_T factorization (kt_factorization/): several projectiles per run (Cuba Vegas)
add_executable(ccbar_kt kt_factorization/ccbar_kt.cpp kt_factorization/kt.cpp)
target_include_directories(ccbar_kt PRIVATE kt_factorization)
target_link_libraries(ccbar_kt PRIVATE amplitude cuba m)
set_target_properties(ccbar_kt PROPERTIES LINK_FLAGS "-no-pie")

add_executable(jpsi_octet_kt kt_factorization/octet_kt.cpp kt_factorization/kt.cpp)
target_include_directories(jpsi_octet_kt PRIVATE kt_factorization)
target_link_libraries(jpsi_octet_kt PRIVATE amplitude cuba m)
set_target_properties(jpsi_octet_kt PROPERTIES LINK_FLAGS "-no-pie")

add_executable(jpsi_singlet_kt kt_factorization/singlet_kt.cpp kt_factorization/kt.cpp color_singlet/integrand.cpp)
target_include_directories(jpsi_singlet_kt PRIVATE kt_factorization color_singlet)
target_link_libraries(jpsi_singlet_kt PRIVATE amplitude cuba m)
set_target_properties(jpsi_singlet_kt PROPERTIES LINK_FLAGS "-no-pie")
