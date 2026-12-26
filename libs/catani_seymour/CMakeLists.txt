# Catani-Seymour dipoles: C++17, standard library only. Used with add_subdirectory
add_library(catani_seymour STATIC src/dipoles.cpp src/integrated.cpp)
target_include_directories(catani_seymour PUBLIC include)
target_compile_features(catani_seymour PUBLIC cxx_std_17)
set_target_properties(catani_seymour PROPERTIES POSITION_INDEPENDENT_CODE ON)
