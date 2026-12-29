add_subdirectory(zephyr)

if (ZEPHYR_PYTHON)
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests
            DESTINATION python
            FILES_MATCHING PATTERN "*.py"
    )
endif()