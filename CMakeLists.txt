cmake_minimum_required (VERSION 3.10)
project (3DMCGlb LANGUAGES CXX)

set(libname "3dMCGlb")
set(exename "3dMCGlb.e")

# require C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 6.0)
        message(FATAL_ERROR "Insufficient gcc version")
    endif()
endif()

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_PREFIX "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
message("prefix = " ${CMAKE_INSTALL_PREFIX})
message("rpath = " ${CMAKE_INSTALL_RPATH})

option (link_with_lib "Link executable with library" ON)
option (unittest "Build Unit tests" OFF)
option (openmp "Generate minimum-bias tables with OpenMP threads" ON)

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++17 -fsanitize=address")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++17")

if (unittest)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_IMPLEMENT_WITH_MAIN")
else (unittest)
    #set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_DISABLE -DNDEBUG")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_DISABLE")
endif (unittest)

if (openmp)
    find_package(OpenMP COMPONENTS CXX)
    if (NOT OpenMP_CXX_FOUND)
        message(WARNING "OpenMP is not found; minimum-bias tables will be "
                        "generated with a single thread")
    endif()
endif (openmp)

include_directories("${CMAKE_HOME_DIRECTORY}/LHAPDF_Lib/include")
include_directories("${CMAKE_HOME_DIRECTORY}/eps09")
link_directories("${CMAKE_HOME_DIRECTORY}/LHAPDF_Lib/lib")

add_subdirectory (src)
