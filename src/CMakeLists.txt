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
if (NOT TARGET tinyxml2::tinyxml2)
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

add_library(POET_RCompat OBJECT Base/RCompat.cpp)
target_link_libraries(POET_RCompat PRIVATE RRuntime)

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
	PUBLIC POET_RCompat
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

file(READ "${PROJECT_SOURCE_DIR}/R_lib/kin_r_library.R" R_KIN_LIB)
file(READ "${PROJECT_SOURCE_DIR}/R_lib/init_r_lib.R" R_INIT_LIB)
file(READ "${PROJECT_SOURCE_DIR}/R_lib/ai_surrogate_model.R" R_AI_SURROGATE_LIB)

configure_file(poet.hpp.in poet.hpp @ONLY)

add_executable(poet poet.cpp)
target_link_libraries(poet PRIVATE POETLib POET_RCompat MPI::MPI_C RRuntime CLI11::CLI11)
target_include_directories(poet PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

add_executable(poet_init initializer.cpp)
target_link_libraries(poet_init PRIVATE POETLib POET_RCompat RRuntime CLI11::CLI11)
target_include_directories(poet_init PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

set_target_properties(poet poet_init PROPERTIES ENABLE_EXPORTS TRUE)

install(TARGETS poet poet_init POET_RCompat DESTINATION bin)
