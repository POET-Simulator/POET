include(FetchContent)
FetchContent_Declare(
	cli11
	QUIET
	GIT_REPOSITORY
	https://github.com/CLIUtils/CLI11.git
	GIT_TAG
	v2.5.0
)
FetchContent_MakeAvailable(cli11)

set(HIGHFIVE_UNIT_TESTS OFF CACHE BOOL "" FORCE)
set(HIGHFIVE_EXAMPLES OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
	highfive
	QUIET
	GIT_REPOSITORY
	https://github.com/highfive-devs/highfive.git
	GIT_TAG
	v3.0.0
)
FetchContent_MakeAvailable(highfive)

find_package(tinyxml2 QUIET)
if(NOT TARGET tinyxml2::tinyxml2)
	FetchContent_Declare(
		tinyxml2
		QUIET
		GIT_REPOSITORY
		https://github.com/leethomason/tinyxml2.git
		GIT_TAG
		10.0.0
	)
	FetchContent_MakeAvailable(tinyxml2)
endif()

add_library(POETLib
	Init/InitialList.cpp
	Init/GridInitializer.cpp
	Init/DiffusionInitializer.cpp
	Init/ChemistryInitializer.cpp
	Core/SimulationState.cpp
	Core/SimulationLoop.cpp
	Core/SimulationMaster.cpp
	Core/SimulationWorker.cpp
	IO/CommandLineParser.cpp
	IO/checkpoint.cpp
	IO/HDF5Reader.cpp
	IO/HDF5Writer.cpp
	IO/XDMFWriter.cpp
	IO/Filters/HDF5FilterZstd.cpp
	IO/Filters/HDF5FilterBlosc.cpp
	IO/Filters/HDF5Filters.cpp
	DataStructures/Field.cpp
	Transport/DiffusionModule.cpp
	Chemistry/WorkDispatcher.cpp
	Chemistry/ChemistryMaster.cpp
	Chemistry/ChemistryWorker.cpp
	Chemistry/Surrogates/AiSurrogateHook.cpp
	Chemistry/Surrogates/Keys/KeyBuilder.cpp
	Chemistry/Surrogates/Transformations/RateTransformer.cpp
	Chemistry/Surrogates/DHT/DHT.c
	Chemistry/Surrogates/DHT/HashFunctions.cpp
	Chemistry/Surrogates/DHT/DhtCache.cpp
	Chemistry/Surrogates/Interpolation/InterpolationEngine.cpp
	Chemistry/Surrogates/PHT/ProximityHashTable.cpp
	Chemistry/Surrogates/PHT/PhtCache.cpp
	Chemistry/Surrogates/SurrogatePipeline.cpp
)

set(POET_TUG_APPROACH "Implicit" CACHE STRING "tug numerical approach to use")
set_property(CACHE POET_TUG_APPROACH PROPERTY STRINGS "Implicit" "Explicit")

if(POET_TUG_APPROACH STREQUAL "Implicit")
	target_compile_definitions(POETLib PRIVATE POET_TUG_BTCS)
elseif(POET_TUG_APPROACH STREQUAL "Explicit")
	target_compile_definitions(POETLib PRIVATE POET_TUG_FTCS)
endif()

target_include_directories(POETLib
	PUBLIC
		"${CMAKE_CURRENT_SOURCE_DIR}"
		"${CMAKE_CURRENT_BINARY_DIR}"
)
target_link_libraries(POETLib
	PUBLIC RRuntime
	PUBLIC litephreeqc
	PUBLIC tug
	PUBLIC MPI::MPI_C
	PUBLIC CLI11::CLI11
	PUBLIC HighFive::HighFive
	PUBLIC tinyxml2::tinyxml2
)

target_compile_definitions(POETLib PUBLIC STRICT_R_HEADERS OMPI_SKIP_MPICXX)

# mark_as_advanced(PHREEQCRM_BUILD_MPI PHREEQCRM_DISABLE_OPENMP)
# set(PHREEQCRM_DISABLE_OPENMP ON CACHE BOOL "" FORCE)

# option(POET_DHT_DEBUG "Build with DHT debug info" OFF)

# if(POET_DHT_DEBUG)
#   target_compile_definitions(poetlib PRIVATE DHT_STATISTICS)
# endif()

# option(POET_PHT_ADDITIONAL_INFO "Enables additional information in the PHT" OFF)

# if (POET_PHT_ADDITIONAL_INFO)
#   target_compile_definitions(poetlib PRIVATE POET_PHT_ADD)
# endif()

find_package(PkgConfig QUIET)

# Check for Zstandard
set(POET_HAVE_ZSTD OFF)
find_package(zstd CONFIG QUIET)
if(TARGET zstd::libzstd_shared OR TARGET zstd::libzstd_static)
	set(POET_HAVE_ZSTD ON)
	if(TARGET zstd::libzstd_shared)
		set(POET_ZSTD_TARGET zstd::libzstd_shared)
	else()
		set(POET_ZSTD_TARGET zstd::libzstd_static)
	endif()
elseif(PKG_CONFIG_FOUND)
	pkg_check_modules(ZSTD QUIET libzstd)
	if(ZSTD_FOUND)
		set(POET_HAVE_ZSTD ON)
	endif()
endif()
if(NOT POET_HAVE_ZSTD)
	find_library(ZSTD_LIB NAMES zstd)
	find_path(ZSTD_INCLUDE_DIR NAMES zstd.h)
	if(ZSTD_LIB AND ZSTD_INCLUDE_DIR)
		set(POET_HAVE_ZSTD ON)
	endif()
endif()

# Check for Blosc
set(POET_HAVE_BLOSC OFF)
find_package(blosc CONFIG QUIET)
if(TARGET
	blosc::blosc
	OR
	TARGET
	blosc::blosc_shared
	OR
	TARGET
	blosc::blosc_static
)
	set(POET_HAVE_BLOSC ON)
	if(TARGET blosc::blosc)
		set(POET_BLOSC_TARGET blosc::blosc)
	elseif(TARGET blosc::blosc_shared)
		set(POET_BLOSC_TARGET blosc::blosc_shared)
	else()
		set(POET_BLOSC_TARGET blosc::blosc_static)
	endif()
elseif(PKG_CONFIG_FOUND)
	pkg_check_modules(BLOSC QUIET blosc)
	if(BLOSC_FOUND)
		set(POET_HAVE_BLOSC ON)
	endif()
endif()
if(NOT POET_HAVE_BLOSC)
	find_library(BLOSC_LIB NAMES blosc)
	find_path(BLOSC_INCLUDE_DIR NAMES blosc.h)
	if(BLOSC_LIB AND BLOSC_INCLUDE_DIR)
		set(POET_HAVE_BLOSC ON)
	endif()
endif()

if(POET_HAVE_ZSTD)
	if(POET_ZSTD_TARGET)
		target_link_libraries(POETLib PUBLIC ${POET_ZSTD_TARGET})
	elseif(ZSTD_LIBRARIES)
		target_link_libraries(POETLib PUBLIC ${ZSTD_LIBRARIES})
		target_include_directories(POETLib PUBLIC ${ZSTD_INCLUDE_DIRS})
	elseif(ZSTD_LIB)
		target_link_libraries(POETLib PUBLIC ${ZSTD_LIB})
		target_include_directories(POETLib PUBLIC ${ZSTD_INCLUDE_DIR})
	endif()
	message(STATUS "POET: Found Zstandard - enabling Zstd HDF5 compression")
else()
	message(STATUS "POET: Zstandard not found - Zstd compression disabled")
endif()

if(POET_HAVE_BLOSC)
	if(POET_BLOSC_TARGET)
		target_link_libraries(POETLib PUBLIC ${POET_BLOSC_TARGET})
	elseif(BLOSC_LIBRARIES)
		target_link_libraries(POETLib PUBLIC ${BLOSC_LIBRARIES})
		target_include_directories(POETLib PUBLIC ${BLOSC_INCLUDE_DIRS})
	elseif(BLOSC_LIB)
		target_link_libraries(POETLib PUBLIC ${BLOSC_LIB})
		target_include_directories(POETLib PUBLIC ${BLOSC_INCLUDE_DIR})
	endif()
	message(STATUS "POET: Found Blosc - enabling Blosc HDF5 compression")
else()
	message(STATUS "POET: Blosc not found - Blosc compression disabled")
endif()

file(READ "${PROJECT_SOURCE_DIR}/R_lib/kin_r_library.R" R_KIN_LIB)
file(READ "${PROJECT_SOURCE_DIR}/R_lib/init_r_lib.R" R_INIT_LIB)
file(READ "${PROJECT_SOURCE_DIR}/R_lib/ai_surrogate_model.R" R_AI_SURROGATE_LIB)

configure_file(poet.hpp.in poet.hpp @ONLY)

add_executable(poet poet.cpp)
target_link_libraries(poet PRIVATE POETLib MPI::MPI_C RRuntime CLI11::CLI11)
target_include_directories(poet PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

add_executable(poet_init initializer.cpp)
target_link_libraries(poet_init PRIVATE POETLib RRuntime CLI11::CLI11)
target_include_directories(poet_init PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

set_target_properties(
	poet
	poet_init
	PROPERTIES
		ENABLE_EXPORTS TRUE
		LINK_FLAGS "-Wl,--undefined=VECTOR_PTR"
)

install(TARGETS poet poet_init DESTINATION bin)
