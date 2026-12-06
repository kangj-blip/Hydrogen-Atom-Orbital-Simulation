cmake_minimum_required(VERSION 4.4)
project(hydrogen_atom_simulation)

set(CMAKE_CXX_STANDARD 14)

find_package(OpenGL REQUIRED)
find_package(GLEW REQUIRED)
find_package(glfw3 REQUIRED)

add_executable(hydrogen_atom_simulation
        hydrogen_atom.cpp)


target_link_libraries(hydrogen_atom_simulation PRIVATE
        OpenGL::GL
        GLEW::GLEW
        glfw
)