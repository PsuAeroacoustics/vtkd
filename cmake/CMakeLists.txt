cmake_minimum_required(VERSION 3.14)

# Project version
project(vtk_shim)

if(${BUILD_TYPE} STREQUAL "")
	set(CMAKE_BUILD_TYPE "Debug")
elseif(${BUILD_TYPE} MATCHES "debug")
	set(CMAKE_BUILD_TYPE "Debug")
elseif(${BUILD_TYPE} MATCHES "release")
	set(CMAKE_BUILD_TYPE "Release")
endif()

# Try VTK 9.2+ component names first (CommonCore etc.); if not found fall back
# to the legacy VTK 9.1 names (vtkCommonCore etc.).  This keeps the build
# working across VTK versions without any hardcoded version suffix in dub.json.
find_package(VTK QUIET COMPONENTS CommonCore CommonDataModel IOXML FiltersCore IOParallelXML)
if(NOT VTK_FOUND)
	find_package(VTK REQUIRED COMPONENTS vtkCommonCore vtkCommonDataModel vtkIOXML vtkFiltersCore vtkIOParallelXML)
endif()

# Build as a SHARED library so all VTK version details (library names, suffix,
# rpath) are owned entirely by cmake.  Callers only need to link -lvtk_shim
# and never need to know the VTK version.
add_library(vtk_shim SHARED ../source/vtkd/vtkd.cpp)

set_property(TARGET vtk_shim PROPERTY CXX_STANDARD 20)

# Embed VTK library paths in the shim's own rpath so it resolves VTK at
# runtime without requiring DYLD_LIBRARY_PATH / LD_LIBRARY_PATH.
set_target_properties(vtk_shim PROPERTIES
	BUILD_WITH_INSTALL_RPATH TRUE
	INSTALL_RPATH_USE_LINK_PATH TRUE
	MACOSX_RPATH TRUE
)

# Link against whichever VTK target names cmake found.
if(TARGET VTK::CommonCore)
	# VTK 9.2+ modern target names
	target_link_libraries(vtk_shim
		VTK::CommonCore VTK::CommonDataModel VTK::IOXML
		VTK::FiltersCore VTK::IOParallelXML)
elseif(TARGET VTK::vtkCommonCore)
	# VTK 9.1 legacy target names
	target_link_libraries(vtk_shim
		VTK::vtkCommonCore VTK::vtkCommonDataModel VTK::vtkIOXML
		VTK::vtkFiltersCore VTK::vtkIOParallelXML)
else()
	target_link_libraries(vtk_shim VTK)
endif()

if(${VTK_MAJOR_VERSION} GREATER_EQUAL "9")
	target_include_directories(vtk_shim PRIVATE "${VTK_PREFIX_PATH}/include/vtk-${VTK_MAJOR_VERSION}.${VTK_MINOR_VERSION}")
else()
	message(NOTICE "Old way")
	target_include_directories(vtk_shim PRIVATE ${VTK_INCLUDE_DIRS})
endif()

target_compile_options(vtk_shim PRIVATE -fPIE -fPIC)
