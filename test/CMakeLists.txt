file(GLOB test_SRC
	CONFIGURE_DEPENDS
	"*.cpp"
	"*.c"
)

find_package(GTest REQUIRED)

add_executable(testPOET ${test_SRC})
target_link_libraries(testPOET GTest::gtest POETLib)
target_include_directories(testPOET PRIVATE "${PROJECT_SOURCE_DIR}/src")
set_target_properties(testPOET PROPERTIES ENABLE_EXPORTS TRUE LINK_FLAGS "-Wl,--undefined=VECTOR_PTR")

get_filename_component(TEST_RInsideSourceFile "RInsidePOET_funcs.R" REALPATH)
configure_file(testDataStructures.hpp.in testDataStructures.hpp)
target_include_directories(testPOET PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

add_custom_target(check
	COMMAND $<TARGET_FILE:testPOET>
	DEPENDS testPOET
)

include(GoogleTest)
gtest_discover_tests(testPOET)
