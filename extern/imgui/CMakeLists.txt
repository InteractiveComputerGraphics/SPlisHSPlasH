set(IMGUI_HEADERS
	imconfig.h
	imgui.h
	imgui_internal.h
	imstb_rectpack.h
	imstb_textedit.h
	imstb_truetype.h
	
	backends/imgui_impl_glfw.h
	backends/imgui_impl_opengl3.h
	backends/imgui_impl_opengl3_loader.h

	# ImPlot (https://github.com/epezent/implot) is compiled into the imgui library
	implot/implot.h
	implot/implot_internal.h
)

set(IMGUI_SOURCES
	imgui.cpp
	#imgui_demo.cpp # useful examples of how to use imgui
	imgui_draw.cpp
	imgui_tables.cpp
	imgui_widgets.cpp
	
	backends/imgui_impl_glfw.cpp
	backends/imgui_impl_opengl3.cpp

	implot/implot.cpp
	implot/implot_items.cpp
)

add_library(imgui
	${IMGUI_HEADERS}
	${IMGUI_SOURCES}
)

target_compile_definitions(imgui PUBLIC -DIMGUI_IMPL_OPENGL_LOADER_GLAD)

add_dependencies(imgui glfw)
target_link_libraries(imgui PUBLIC glfw)

target_include_directories(glfw PUBLIC ${CMAKE_CURRENT_LIST_DIR})
# implot.cpp includes "imgui.h", users include "implot.h"
target_include_directories(imgui PUBLIC ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/implot)
set_target_properties(imgui PROPERTIES FOLDER "External Dependencies")
set_target_properties(imgui PROPERTIES DEBUG_POSTFIX ${CMAKE_DEBUG_POSTFIX})
set_target_properties(imgui PROPERTIES RELWITHDEBINFO_POSTFIX ${CMAKE_RELWITHDEBINFO_POSTFIX})
set_target_properties(imgui PROPERTIES MINSIZEREL_POSTFIX ${CMAKE_MINSIZEREL_POSTFIX})

