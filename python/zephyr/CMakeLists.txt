set(MODULE zeppy)
pybind11_add_module(
        ${MODULE}
        bindings.cpp
        bind_geom.cpp
)
target_link_libraries(${MODULE} PUBLIC zephyr)

install(TARGETS ${MODULE} DESTINATION python/zephyr)
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
        DESTINATION python
        FILES_MATCHING PATTERN "*.py"
)