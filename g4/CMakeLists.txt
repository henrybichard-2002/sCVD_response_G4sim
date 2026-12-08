cmake_minimum_required(VERSION 3.20)
project(b7sim CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Geant4 11.5 REQUIRED)
include(${Geant4_USE_FILE})

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
add_executable(b7sim ${sources})
target_include_directories(b7sim PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(b7sim ${Geant4_LIBRARIES})

install(TARGETS b7sim DESTINATION bin)
