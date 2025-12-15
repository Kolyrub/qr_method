cmake_minimum_required(VERSION 3.10)
project(QR_Eigenvalues VERSION 1.0.0)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Флаги компиляции
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -O3")

# Исходные файлы
set(SOURCES
    main.cpp
    solve.cpp
    eigenvalues.cpp
    hessenberg.cpp
    qr_reflector.cpp
)

# Исполняемый файл
add_executable(eigenqr ${SOURCES})

# Установка (опционально)
install(TARGETS eigenqr DESTINATION bin)