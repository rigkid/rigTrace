file(READ "${CMAKE_CURRENT_LIST_DIR}/pack.json" PACK_JSON)
string(JSON PACK_NAME GET "${PACK_JSON}" name)

foreach(_dep IN ITEMS rigPlotComponent rigImage rigPotrace rigVectorEditor)
	if(NOT TARGET ${_dep})
		if(DEFINED RIGKIT_ROOT AND NOT RIGKIT_ROOT STREQUAL "")
			set(_dir "${RIGKIT_ROOT}/packs/${_dep}")
		else()
			set(_dir "${CMAKE_SOURCE_DIR}/packs/${_dep}")
		endif()
		if(EXISTS "${_dir}/CMakeLists.txt")
			add_subdirectory("${_dir}" "${CMAKE_BINARY_DIR}/packs/${_dep}")
		endif()
	endif()
endforeach()

add_library(${PACK_NAME} STATIC
	src/rigTrace.cpp
	src/rigTrace.h
	src/Trace.h
	src/TraceClassify.cpp
	src/TraceContour.cpp
	src/TraceEdit.cpp
	src/TraceInternal.h
	src/TraceQuantize.cpp
	src/TraceSettings.h
	src/TraceStack.cpp
	src/TraceStack.h
)
target_link_libraries(${PACK_NAME} PUBLIC rigkit)
foreach(_dep IN ITEMS rigPlotComponent rigImage rigPotrace rigVectorEditor)
	if(TARGET ${_dep})
		target_link_libraries(${PACK_NAME} PUBLIC ${_dep})
	endif()
endforeach()
target_include_directories(${PACK_NAME} PUBLIC
	$<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/src>
)

if(EXISTS "${CMAKE_CURRENT_LIST_DIR}/tools/trace_smoke.cpp")
	add_executable(trace_smoke "${CMAKE_CURRENT_LIST_DIR}/tools/trace_smoke.cpp")
	target_link_libraries(trace_smoke PRIVATE ${PACK_NAME})
endif()

message(STATUS "Configured pack: ${PACK_NAME} (colour plates)")
