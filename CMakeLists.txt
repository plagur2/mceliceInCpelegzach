cmake_minimum_required(VERSION 3.27)
project(untitled7 C ASM)

set(CMAKE_C_STANDARD 99)

add_executable(untitled7 main.c mceliece_asm.S)
