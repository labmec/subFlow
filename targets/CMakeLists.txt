add_executable(test-darcy test-darcy.cpp)
target_link_libraries(test-darcy PRIVATE subFlow_lib)

add_executable(test-transport test-transport.cpp)
target_link_libraries(test-transport PRIVATE subFlow_lib)

add_executable(test-unsaturated-reservoir-vacuum test-unsaturated-reservoir-vacuum.cpp)
target_link_libraries(test-unsaturated-reservoir-vacuum PRIVATE subFlow_lib)

add_executable(test-gravity-segregation test-gravity-segregation.cpp)
target_link_libraries(test-gravity-segregation PRIVATE subFlow_lib)

add_executable(radial-filtration radial-filtration.cpp)
target_link_libraries(radial-filtration PRIVATE subFlow_lib)

add_executable(radial-filtration-3d radial-filtration-3d.cpp)
target_link_libraries(radial-filtration-3d PRIVATE subFlow_lib)

add_executable(three-layers three-layers.cpp)
target_link_libraries(three-layers PRIVATE subFlow_lib)

add_executable(module-gravity-segregation module-gravity-segregation.cpp)
target_link_libraries(module-gravity-segregation PRIVATE subFlow_lib)

add_executable(module-radial-filtration module-radial-filtration.cpp)
target_link_libraries(module-radial-filtration PRIVATE subFlow_lib)

add_executable(module-vacuum module-vacuum.cpp)
target_link_libraries(module-vacuum PRIVATE subFlow_lib)

add_executable(test-carter-filtercake test-carter-filtercake.cpp)
target_link_libraries(test-carter-filtercake PRIVATE subFlow_lib)

add_executable(module-deep-filtration module-deep-filtration.cpp)
target_link_libraries(module-deep-filtration PRIVATE subFlow_lib)

add_executable(module-obstructed-sandscreen module-obstructed-sandscreen.cpp)
target_link_libraries(module-obstructed-sandscreen PRIVATE subFlow_lib)

add_executable(module-obstructed-sandscreen2 module-obstructed-sandscreen2.cpp)
target_link_libraries(module-obstructed-sandscreen2 PRIVATE subFlow_lib)

add_executable(module-obstructed-sandscreen3 module-obstructed-sandscreen3.cpp)
target_link_libraries(module-obstructed-sandscreen3 PRIVATE subFlow_lib)
add_executable(module-hydrostatic module-hydrostatic.cpp)
target_link_libraries(module-hydrostatic PRIVATE subFlow_lib)

add_executable(AdjustPermeability AdjustPermeability.cpp)
target_link_libraries(AdjustPermeability PRIVATE subFlow_lib)

add_executable(map-dye map-dye.cpp)
target_link_libraries(map-dye PRIVATE subFlow_lib)

add_executable(AdjustPermeabilityDye AdjustPermeabilityDye.cpp)
target_link_libraries(AdjustPermeabilityDye PRIVATE subFlow_lib)
