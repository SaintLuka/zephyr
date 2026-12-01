set(ZEPHYR_MATH_SLE_SRC
    ${CMAKE_CURRENT_SOURCE_DIR}/tridiagonal.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/iter_methods.cpp
    PARENT_SCOPE)

install(FILES
        ${CMAKE_CURRENT_SOURCE_DIR}/tridiagonal.h
        ${CMAKE_CURRENT_SOURCE_DIR}/iter_methods.h
        DESTINATION
        include/${PROJECT_NAME}/math/sle)