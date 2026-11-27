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
    common/amplitudelib.cpp
    common/datafile.cpp
    common/interpolation.cpp
    common/tools.cpp
    common/fourier.c
)
target_include_directories(amplitude PUBLIC common)
target_link_libraries(amplitude PUBLIC GSL::gsl GSL::gslcblas)

# Prebuilt Cuba library (Suave integrator, used by the color-singlet channel)
add_library(cuba STATIC IMPORTED)
set_target_properties(cuba PROPERTIES
    IMPORTED_LOCATION ${CMAKE_SOURCE_DIR}/cuba/lib/libcuba.a
    INTERFACE_INCLUDE_DIRECTORIES ${CMAKE_SOURCE_DIR}/cuba/include
)

# Color-singlet channel (finite-Nc or large-Nc quadrupole, Cuba Suave)
add_executable(jpsi_singlet
    color_singlet/main.cpp
    color_singlet/integrand.cpp
    color_singlet/largeNc.cpp
)
target_include_directories(jpsi_singlet PRIVATE color_singlet)
target_link_libraries(jpsi_singlet PRIVATE amplitude cuba m)

# Color-octet channel (dipoles in momentum space, GSL VEGAS)
add_executable(jpsi_octet
    color_octet/main.cpp
    color_octet/dipoles.cpp
)
target_include_directories(jpsi_octet PRIVATE color_octet)
target_link_libraries(jpsi_octet PRIVATE amplitude)
