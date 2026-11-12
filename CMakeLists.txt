cmake_minimum_required(VERSION 3.21)
project(isoSeqQC
	VERSION 0.2
	LANGUAGES CXX
)
include(CheckCXXCompilerFlag)

set(CMAKE_CXX_EXTENSIONS OFF)
if (NOT DEFINED CMAKE_CXX_STANDARD)
	set(CMAKE_CXX_STANDARD 17)
endif()

# Adding a Profile build type
get_property(isMultiConfig GLOBAL
	PROPERTY GENERATOR_IS_MULTICONFIG
)
if(isMultiConfig)
	if(NOT "Profile" IN_LIST CMAKE_CONFIGURATION_TYPES)
		list(APPEND CMAKE_CONFIGURATION_TYPES Profile)
	endif()
	if(NOT "Test" IN_LIST CMAKE_CONFIGURATION_TYPES)
		list(APPEND CMAKE_CONFIGURATION_TYPES Test)
	endif()
else()
	set(allowedBuildTypes Debug Release Profile Test)
	set_property(CACHE CMAKE_BUILD_TYPE PROPERTY
		STRINGS "${allowedBuildTypes}"
	)
	if(NOT CMAKE_BUILD_TYPE)
		set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE) # default build type is Release
	elseif(NOT CMAKE_BUILD_TYPE IN_LIST allowedBuildTypes)
		message(FATAL_ERROR
			"Unknown build type ${CMAKE_BUILD_TYPE}"
		)
	endif()
endif()
#
# Set warnings
#
set(CLANG_WARNINGS
	-Wall
	-Wextra
	-Wconversion
	-Wpedantic
	-Wshadow
	-Wnon-virtual-dtor
	-Wold-style-cast
	-Wcast-align
	-Woverloaded-virtual
	-Wsign-conversion
	-Wnull-dereference
	-Wdouble-promotion
	-Wformat=2
	-Wimplicit-fallthrough
)
set(GCC_WARNINGS
	${CLANG_WARNINGS} 
	-Wmisleading-indentation
	-Wduplicated-cond
	-Wduplicated-branches
	-Wlogical-op
	-Wuseless-cast
)

if(CMAKE_CXX_COMPILER_ID MATCHES ".*Clang")
	set(PROJECT_WARNINGS_CXX ${CLANG_WARNINGS})
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
	set(PROJECT_WARNINGS_CXX ${GCC_WARNINGS})
else()
	message(AUTHOR_WARNING "No compiler warnings set for CXX compiler: ${CMAKE_CXX_COMPILER_ID}")
endif()
include(ExternalProject)
ExternalProject_Add(htslib
	GIT_REPOSITORY         https://github.com/samtools/htslib
	GIT_TAG                c1f35d67dd5ff1e226d94abe7b850f28c60f5910
	GIT_SUBMODULES_RECURSE TRUE
	GIT_PROGRESS           TRUE
	CONFIGURE_COMMAND      autoreconf -i <SOURCE_DIR>
	COMMAND                <SOURCE_DIR>/configure
	BUILD_COMMAND          make
	INSTALL_COMMAND        ""  # no need to install system-wide
	EXCLUDE_FROM_ALL       TRUE
	SYSTEM                 # to disable warnings
)
ExternalProject_Get_Property(htslib BINARY_DIR)
set(htslib_BINARY_DIR ${BINARY_DIR})
ExternalProject_Get_Property(htslib SOURCE_DIR)
set(htslib_SOURCE_DIR ${SOURCE_DIR})

#
# Tests with Catch2
#
include(FetchContent)
option(BUILD_TESTS
	"Build tests"
	OFF
)
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTS)
	set (FETCHCONTENT_QUIET FALSE)
	FetchContent_Declare(
	  Catch2
	  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
	  GIT_TAG        v3.5.2 # or a later release
	  GIT_PROGRESS   TRUE
	  SYSTEM                # to disable Catch2 warnings
	)
	FetchContent_MakeAvailable(Catch2)
endif()
#
# Documentation
#
option(BUILD_DOCS
	"Build docs"
	OFF
)
if(PROJECT_IS_TOP_LEVEL AND BUILD_DOCS)
	add_subdirectory(docs)
endif()
#
# Find active available sanitizers
#
# check_cxx_compiler_flag only adds the flag to the compile step of its test program,
# so the sanitizer flag must also be passed to the linker; without it the sanitizer runtime
# is missing, the test program fails to link, and the sanitizer is reported as unavailable.
# The result variables are named *_LINKS so that stale cached results from the old check are not reused.
set(SANITIZER_LIST "")
if(CMAKE_CXX_COMPILER_ID MATCHES ".*Clang" OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
	set(SANITIZERS "")
	set(CMAKE_REQUIRED_LINK_OPTIONS -fsanitize=address)
	check_cxx_compiler_flag(-fsanitize=address ADDRESS_SANITIZER_LINKS)
	set(CMAKE_REQUIRED_LINK_OPTIONS -fsanitize=leak)
	check_cxx_compiler_flag(-fsanitize=leak    LEAK_SANITIZER_LINKS)
	unset(CMAKE_REQUIRED_LINK_OPTIONS)
	#check_cxx_compiler_flag(-fsanitize=undefined  HAS_UNDEFINED_SANITIZER)
	if(ADDRESS_SANITIZER_LINKS)
		list(APPEND SANITIZERS "address")
	endif()
	if(LEAK_SANITIZER_LINKS)
		list(APPEND SANITIZERS "leak")
	endif()
	# weird linking errors with UBSAN
	#if(${HAS_UNDEFINED_SANITIZER})
	#	list(APPEND SANITIZERS "undefined")
	#endif()
	list(JOIN
		SANITIZERS
		","
		SANITIZER_LIST)
endif()

set(CMAKE_CXX_FLAGS_RELEASE
	"-O3 -DNDEBUG"
)

set(CMAKE_CXX_FLAGS_PROFILE
	"-g -p -O3 -DNDEBUG"
)

set(CMAKE_CXX_FLAGS_DEBUG
	"-g -O1"
)

set(CMAKE_CXX_FLAGS_TEST
	"-g -O3"
)

include(GNUInstallDirs)
# executables
add_executable(exoncoverage
	${CMAKE_CURRENT_LIST_DIR}/apps/exoncoverage.cpp
)
target_include_directories(exoncoverage
	PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include
)
target_include_directories(exoncoverage SYSTEM
	PRIVATE ${htslib_SOURCE_DIR}/htslib
)
target_link_libraries(exoncoverage
	PRIVATE isoseqAln
)
target_compile_options(exoncoverage
	PRIVATE ${PROJECT_WARNINGS_CXX}
)
set_target_properties(exoncoverage PROPERTIES
	CXX_STANDARD_REQUIRED ON
)
install(TARGETS exoncoverage
	RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

add_executable(partialmaps
	${CMAKE_CURRENT_LIST_DIR}/apps/partialmaps.cpp
)
target_include_directories(partialmaps
	PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include
)
target_include_directories(partialmaps SYSTEM
	PRIVATE ${htslib_SOURCE_DIR}/htslib
)
target_link_libraries(partialmaps
	PRIVATE isoseqAln
)
target_compile_options(partialmaps
	PRIVATE ${PROJECT_WARNINGS_CXX}
)
set_target_properties(partialmaps PROPERTIES
	CXX_STANDARD_REQUIRED ON
)
install(TARGETS partialmaps
	RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

add_executable(addremaps
	${CMAKE_CURRENT_LIST_DIR}/apps/addremaps.cpp
)
target_include_directories(addremaps
	PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include
)
target_include_directories(addremaps SYSTEM
	PRIVATE ${htslib_SOURCE_DIR}/htslib
)
target_link_libraries(addremaps
	PRIVATE isoseqAln
)
target_compile_options(addremaps
	PRIVATE ${PROJECT_WARNINGS_CXX}
)
set_target_properties(addremaps PROPERTIES
	CXX_STANDARD_REQUIRED ON
)
install(TARGETS addremaps
	RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
# library
add_library(isoseqAln
	${CMAKE_CURRENT_LIST_DIR}/src/isoseqAlgn.cpp
	${CMAKE_CURRENT_LIST_DIR}/src/helperFunctions.cpp
)
add_dependencies(isoseqAln htslib)
target_link_libraries(isoseqAln
	PRIVATE ${htslib_BINARY_DIR}/libhts.so
)
target_include_directories(isoseqAln
	PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include
)
target_include_directories(isoseqAln SYSTEM
	PRIVATE ${htslib_SOURCE_DIR}/htslib
)
set_target_properties(isoseqAln PROPERTIES
	POSITION_INDEPENDENT_CODE ON
	CXX_STANDARD_REQUIRED ON
)
# no install for now

# tests
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTS)
	add_executable(tests
		tests/tests.cpp
	)
	add_dependencies(tests
		htslib
	)
	target_link_libraries(tests
		PRIVATE isoseqAln
		PRIVATE ${htslib_BINARY_DIR}/libhts.so
		PRIVATE Catch2::Catch2WithMain
	)
	target_include_directories(tests
		PRIVATE ${htslib_SOURCE_DIR}/htslib
		PRIVATE include
	)
	include(CTest)
	include(Catch)
	catch_discover_tests(tests)
endif()

#
# Sanitizers (only when building tests)
#
# Every first-party target is compiled with the sanitizers, and every executable is also linked with them
# so that the sanitizer runtime is present. htslib is not instrumented, but the sanitizer runtime
# still intercepts its memory allocation.
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTS)
	if(SANITIZER_LIST)
		message(STATUS "Sanitizers enabled: ${SANITIZER_LIST}")
		set(sanitizedExecutables exoncoverage partialmaps addremaps tests)
		target_compile_options(isoseqAln
			PRIVATE -fsanitize=${SANITIZER_LIST} -fno-omit-frame-pointer
		)
		foreach(eachExecutable IN LISTS sanitizedExecutables)
			target_compile_options(${eachExecutable}
				PRIVATE -fsanitize=${SANITIZER_LIST} -fno-omit-frame-pointer
			)
			target_link_options(${eachExecutable}
				PRIVATE -fsanitize=${SANITIZER_LIST}
			)
		endforeach()
	else()
		message(WARNING "No sanitizers available; tests will run without them")
	endif()
	# libstdc++ bounds checks (e.g., back() on an empty container) catch errors the sanitizers miss
	# when the out-of-bounds access stays inside an object; this does not change the ABI
	foreach(eachTarget IN ITEMS isoseqAln exoncoverage partialmaps addremaps tests)
		target_compile_definitions(${eachTarget}
			PRIVATE _GLIBCXX_ASSERTIONS
		)
	endforeach()
endif()
