#include "Simulator_GUI_imgui.h"
#include "GUI/OpenGL/MiniGL.h"
#include "GUI/imgui/imguiParameters.h"
#include "SPlisHSPlasH/Simulation.h"
#include "SPlisHSPlasH/TimeManager.h"
#include "../OpenGL/Simulator_OpenGL.h"
#include "SPlisHSPlasH/Utilities/SceneLoader.h"
#include "GUI/OpenGL/Selection.h"
#include "Utilities/FileSystem.h"
#include "Utilities/Logger.h"
#include "Simulator/SceneConfiguration.h"
#include "LogWindow.h"

#include "imgui.h"
#include "imgui_internal.h"
#include "implot.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>
#include <limits>
#include <cmath>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <cctype>
#include <algorithm>


using namespace SPH;
using namespace Utilities;

Simulator_GUI_imgui::Simulator_GUI_imgui(SimulatorBase *base) :
	Simulator_GUI_Base(base)
{	
	m_currentFluidModel = 0;
	m_currentScaleIndex = 0;
	m_vsync = false;
	m_alt_camera = false;
	m_iniFound = false;
	m_showLogWindow = true;
	m_context = nullptr;
	m_dockSpaceId = 0;
	m_logWindow = nullptr;
	m_showLogWindow = true;
}

Simulator_GUI_imgui::~Simulator_GUI_imgui(void)
{	
	imguiParameters::cleanup();
	delete m_logWindow;
}

void Simulator_GUI_imgui::init(const char *name)
{
	m_logWindow = new LogWindow();

	// Setup Dear ImGui context
	IMGUI_CHECKVERSION();
	m_context = ImGui::CreateContext();
	ImPlot::CreateContext();

	// Add .ini handle for UserData type
	ImGuiSettingsHandler ini_handler;
	ini_handler.TypeName = "SPHSimulator";
	ini_handler.TypeHash = ImHashStr("SPHSimulator");
	ini_handler.ReadOpenFn = readOpenIni;
	ini_handler.ReadLineFn = readIni;
	ini_handler.WriteAllFn = writeIni;
	ini_handler.ApplyAllFn = applySettings;
	ini_handler.UserData = this;
	m_context->SettingsHandlers.push_back(ini_handler);

	// load ini file before window is created
	ImGuiIO& io = ImGui::GetIO(); (void)io;
	io.ConfigFlags |= ImGuiConfigFlags_DockingEnable;           // Enable Docking
	ImGui::LoadIniSettingsFromDisk(io.IniFilename);

	MiniGL::init(1280, 960, name, m_userSettings.vsync, m_userSettings.maximized, m_userSettings.alt_camera);
	MiniGL::initLights();

	const Utilities::SceneLoader::Scene& scene = SceneConfiguration::getCurrent()->getScene();
	const bool sim2D = scene.sim2D;
	if (sim2D)
		MiniGL::setViewport(40.0, 0.1f, 500.0, m_simulatorBase->getCameraPosition(), m_simulatorBase->getCameraLookAt());
	else
		MiniGL::setViewport(40.0, 0.1f, 500.0, m_simulatorBase->getCameraPosition(), m_simulatorBase->getCameraLookAt());
	MiniGL::setSelectionFunc(selection, this);
	// after each simulation step: record plot data and statistics, check stop conditions
	m_timeStepCBId = m_simulatorBase->addTimeStepCB(std::bind(&Simulator_GUI_imgui::timeStepCallback, this));
	MiniGL::addKeyFunc(GLFW_KEY_I, 0, std::bind(&Simulator_GUI_imgui::particleInfo, this));
	MiniGL::addKeyFunc(GLFW_KEY_S, GLFW_MOD_CONTROL, std::bind(&SimulatorBase::saveState, m_simulatorBase, ""));
#ifdef USE_NFD_FILE_DIALOG
	MiniGL::addKeyFunc(GLFW_KEY_L, GLFW_MOD_CONTROL, std::bind(&SimulatorBase::loadStateDialog, m_simulatorBase));
#endif
	MiniGL::addKeyFunc(GLFW_KEY_W, GLFW_MOD_CONTROL, std::bind(&SimulatorBase::writeScene, m_simulatorBase));
	MiniGL::addKeyFunc(GLFW_KEY_KP_ADD, 0, std::bind(&SimulatorBase::singleTimeStep, m_simulatorBase));

	Simulator_OpenGL::initShaders(m_simulatorBase->getExePath() + "/resources/shaders");

	const int width = MiniGL::getWidth();
	const int height = MiniGL::getHeight();

	initImgui();
	initImguiParameters();

	MiniGL::addKeyboardFunc([](int key, int scancode, int action, int mods) -> bool { ImGui_ImplGlfw_KeyCallback(MiniGL::getWindow(), key, scancode, action, mods); return ImGui::GetIO().WantCaptureKeyboard; });
	MiniGL::addCharFunc([](int key, int action) -> bool { ImGui_ImplGlfw_CharCallback(MiniGL::getWindow(), key); return ImGui::GetIO().WantCaptureKeyboard; });
	MiniGL::addMousePressFunc([](int button, int action, int mods) -> bool { ImGui_ImplGlfw_MouseButtonCallback(MiniGL::getWindow(), button, action, mods); return ImGui::GetIO().WantCaptureMouse; });
	MiniGL::addMouseWheelFunc([](int pos, double xoffset, double yoffset) -> bool { ImGui_ImplGlfw_ScrollCallback(MiniGL::getWindow(), xoffset, yoffset); return ImGui::GetIO().WantCaptureMouse; });

	MiniGL::setClientIdleFunc(std::bind(&SimulatorBase::timeStep, m_simulatorBase));
	MiniGL::setClientDestroyFunc(std::bind(&Simulator_GUI_imgui::destroy, this));
	MiniGL::addKeyFunc(GLFW_KEY_R, 0, std::bind(&SimulatorBase::reset, m_simulatorBase));
	MiniGL::addKeyFunc(GLFW_KEY_W, 0, Simulator_GUI_imgui::switchDrawMode);
	MiniGL::addKeyFunc(GLFW_KEY_SPACE, 0, std::bind(&Simulator_GUI_imgui::switchPause, this));
	MiniGL::addKeyFunc(GLFW_KEY_M, 0, std::bind(&SimulatorBase::determineMinMaxOfScalarField, m_simulatorBase));
	MiniGL::addKeyFunc(GLFW_KEY_F, 0, std::bind(&Simulator_GUI_imgui::focusOnSelection, this));
	MiniGL::addKeyFunc(GLFW_KEY_F, GLFW_MOD_SHIFT, std::bind(&Simulator_GUI_imgui::resetRotationCenter, this));
	MiniGL::setClientSceneFunc(std::bind(&Simulator_GUI_imgui::render, this));

	// apply user settings from ini file 
	if (m_iniFound)
	{
		MiniGL::setWindowPos(m_userSettings.win_x, m_userSettings.win_y);
		MiniGL::setWindowSize(m_userSettings.win_width, m_userSettings.win_height);
	}
}

void Simulator_GUI_imgui::initStyle()
{
	m_context->Style = ImGuiStyle();

	// Setup Dear ImGui style
	ImGui::StyleColorsDark();

	ImGuiStyle* style = &ImGui::GetStyle();
	ImVec4* colors = style->Colors;
	colors[ImGuiCol_Text] = ImVec4(1.00f, 1.00f, 1.00f, 1.00f);
	colors[ImGuiCol_WindowBg] = ImVec4(0.1f, 0.1f, 0.1f, 1.0f);
	style->FrameBorderSize = 0.5f;
	style->FrameRounding = 3.0f;
	style->TabBorderSize = 1.0f;
	style->WindowRounding = 6.0f;
	style->ScaleAllSizes(1);
}

void* Simulator_GUI_imgui::readOpenIni(ImGuiContext* ctx, ImGuiSettingsHandler* handler, const char* name)
{
	Simulator_GUI_imgui* gui = (Simulator_GUI_imgui*)handler->UserData;
	return &gui->m_userSettings;
}

void Simulator_GUI_imgui::readIni(ImGuiContext* ctx, ImGuiSettingsHandler* handler, void* entry, const char* line)
{ 
	Simulator_GUI_imgui* gui = (Simulator_GUI_imgui*)handler->UserData;
	UserSettings* settings = (UserSettings*)entry;
	int x, y, w, h;
	int i;
	if (sscanf(line, "pos=%d,%d", &x, &y) == 2) { settings->win_x = x; settings->win_y = y; }
	else if (sscanf(line, "size=%d,%d", &w, &h) == 2) { settings->win_width = w; settings->win_height = h; }
	else if (sscanf(line, "scale=%d", &i) == 1) { settings->scaleIndex = i; }
	else if (sscanf(line, "maximized=%d", &i) == 1) { settings->maximized = (i != 0); }
	else if (sscanf(line, "vsync=%d", &i) == 1) { settings->vsync = (i != 0); }
	else if (sscanf(line, "alt_camera=%d", &i) == 1) { settings->alt_camera = (i != 0); }
	else if (sscanf(line, "show_log_window=%d", &i) == 1) { settings->show_log_window = (i != 0); }
	else if (sscanf(line, "show_particle_info_window=%d", &i) == 1) { settings->show_particle_info_window = (i != 0); }
	else if (sscanf(line, "show_statistics_window=%d", &i) == 1) { settings->show_statistics_window = (i != 0); }
	else if (sscanf(line, "stats_record_in_background=%d", &i) == 1) { settings->stats_record_in_background = (i != 0); }
	else if (sscanf(line, "log_filter=%d", &i) == 1) { settings->log_filter = i; }
}

void Simulator_GUI_imgui::writeIni(ImGuiContext* ctx, ImGuiSettingsHandler* handler, ImGuiTextBuffer* out_buf)
{ 
	Simulator_GUI_imgui* gui = (Simulator_GUI_imgui*)handler->UserData;
	out_buf->reserve(out_buf->size() + 200);
	out_buf->appendf("[%s][%s]\n", handler->TypeName, "Settings");
	out_buf->appendf("scale=%d\n", gui->m_currentScaleIndex);

	int x, y;
	MiniGL::getWindowPos(x, y);
	out_buf->appendf("pos=%d,%d\n", x, y);

	int w, h;
	MiniGL::getWindowSize(w, h);
	out_buf->appendf("size=%d,%d\n", w, h);
	out_buf->appendf("maximized=%d\n", MiniGL::getWindowMaximized());

	out_buf->appendf("vsync=%d\n", gui->m_vsync);
	out_buf->appendf("alt_camera=%d\n", gui->m_alt_camera);
	out_buf->appendf("show_log_window=%d\n", gui->m_showLogWindow);
	out_buf->appendf("show_particle_info_window=%d\n", gui->m_showParticleInfoWindow);
	out_buf->appendf("show_statistics_window=%d\n", gui->m_showStatisticsWindow);
	out_buf->appendf("stats_record_in_background=%d\n", gui->m_statRecordInBackground);
	out_buf->appendf("log_filter=%d\n", gui->m_logWindow->getSelectedFilter());
}

void Simulator_GUI_imgui::applySettings(ImGuiContext* ctx, ImGuiSettingsHandler* handler)
{
	Simulator_GUI_imgui* gui = (Simulator_GUI_imgui*)handler->UserData;
	UserSettings* settings = (UserSettings*) &gui->m_userSettings;
	gui->m_currentScaleIndex = settings->scaleIndex;
	gui->m_vsync = settings->vsync;
	gui->m_alt_camera = settings->alt_camera;
	gui->m_showLogWindow = settings->show_log_window;
	gui->m_showParticleInfoWindow = settings->show_particle_info_window;
	gui->m_showStatisticsWindow = settings->show_statistics_window;
	gui->m_statRecordInBackground = settings->stats_record_in_background;
	gui->m_iniFound = true;
	gui->m_logWindow->setSelectedFilter(settings->log_filter);
}

void Simulator_GUI_imgui::initImgui()
{
	ImGuiIO& io = ImGui::GetIO(); (void)io;
	
	std::string font = Utilities::FileSystem::normalizePath(m_simulatorBase->getExePath() + "/resources/fonts/Roboto-Medium.ttf");
	std::string font2 = Utilities::FileSystem::normalizePath(m_simulatorBase->getExePath() + "/resources/fonts/Cousine-Regular.ttf");

	m_scales.push_back(1.0f);
	m_scales.push_back(1.25f);
	m_scales.push_back(1.5f);
	m_scales.push_back(1.75f);
	m_scales.push_back(2.0f);

	for(int i=0; i < 5; i++)
		m_fonts.push_back(io.Fonts->AddFontFromFileTTF(font.c_str(), m_baseSize * m_scales[i]));
	for (int i = 0; i < 5; i++)
		m_fonts2.push_back(io.Fonts->AddFontFromFileTTF(font2.c_str(), m_baseSize * m_scales[i]));

	initStyle();

	// Setup Platform/Renderer bindings
	ImGui_ImplGlfw_InitForOpenGL(MiniGL::getWindow(), false);
	const char* glsl_version = "#version 330";
	ImGui_ImplOpenGL3_Init(glsl_version);
}

void Simulator_GUI_imgui::initImguiParameters()
{
	imguiParameters::imguiNumericParameter<Real>* timeParam = new imguiParameters::imguiNumericParameter<Real>();
	timeParam->description = "Current simulation time";
	timeParam->label = "Time";
	timeParam->readOnly = true;
	timeParam->getFct = []() -> Real { return TimeManager::getCurrent()->getTime(); };
	imguiParameters::addParam("General", "General", timeParam);

	imguiParameters::imguiNumericParameter<Real>* timeStepSizeParam = new imguiParameters::imguiNumericParameter<Real>();
	timeStepSizeParam->description = "Set time step size";
	timeStepSizeParam->label = "Time step size";
	timeStepSizeParam->minValue = static_cast<Real>(0.00001);
	timeStepSizeParam->maxValue = static_cast<Real>(0.1);
	timeStepSizeParam->getFct = []() -> Real { return TimeManager::getCurrent()->getTimeStepSize(); };
	timeStepSizeParam->setFct = [](Real v) { TimeManager::getCurrent()->setTimeStepSize(v); };
	imguiParameters::addParam("General", "General", timeStepSizeParam);

	imguiParameters::imguiBoolParameter* wireframeParam = new imguiParameters::imguiBoolParameter();
	wireframeParam->description = "Switch wireframe mode";
	wireframeParam->label = "Wireframe";
	wireframeParam->readOnly = false;
	wireframeParam->getFct = []() -> bool { return MiniGL::getDrawMode() == GL_LINE; };
	wireframeParam->setFct = [](bool v) {
		if (!v)
			MiniGL::setDrawMode(GL_FILL);
		else
			MiniGL::setDrawMode(GL_LINE);
	};
	imguiParameters::addParam("Visualization", "General", wireframeParam);

	imguiParameters::imguiBoolParameter* colorBarParam = new imguiParameters::imguiBoolParameter();
	colorBarParam->description = "Show a color bar with the color map and its range in the 3D view.";
	colorBarParam->label = "Color bar";
	colorBarParam->readOnly = false;
	colorBarParam->getFct = [this]() -> bool { return m_showColorBar; };
	colorBarParam->setFct = [this](bool v) { m_showColorBar = v; };
	imguiParameters::addParam("Visualization", "General", colorBarParam);

	imguiParameters::imguiCustomParameter* clipPlaneParam = new imguiParameters::imguiCustomParameter();
	clipPlaneParam->label = "Clipping plane";
	clipPlaneParam->drawFct = [this]() { createClipPlaneGUI(); };
	imguiParameters::addParam("Visualization", "Clipping plane", clipPlaneParam);

	imguiParameters::imguiCustomParameter* cameraParam = new imguiParameters::imguiCustomParameter();
	cameraParam->label = "Camera";
	cameraParam->drawFct = [this]() { createCameraGUI(); };
	imguiParameters::addParam("Visualization", "Camera", cameraParam);

	imguiParameters::imguiCustomParameter* neighborsParam = new imguiParameters::imguiCustomParameter();
	neighborsParam->label = "Neighbors";
	neighborsParam->drawFct = [this]() { createNeighborsGUI(); };
	imguiParameters::addParam("Visualization", "Neighbors", neighborsParam);

	imguiParameters::imguiCustomParameter* trajectoriesParam = new imguiParameters::imguiCustomParameter();
	trajectoriesParam->label = "Trajectories";
	trajectoriesParam->drawFct = [this]() { createTrajectoriesGUI(); };
	imguiParameters::addParam("Visualization", "Trajectories", trajectoriesParam);

	imguiParameters::imguiCustomParameter* arrowsParam = new imguiParameters::imguiCustomParameter();
	arrowsParam->label = "Arrows";
	arrowsParam->drawFct = [this]() { createArrowsGUI(); };
	imguiParameters::addParam("Visualization", "Arrows", arrowsParam);

	imguiParameters::imguiCustomParameter* stopParam = new imguiParameters::imguiCustomParameter();
	stopParam->label = "Stop conditions";
	stopParam->drawFct = [this]() { createStopConditionsGUI(); };
	imguiParameters::addParam("Debug Tools", "Stop conditions", stopParam);
}

bool Simulator_GUI_imgui::alignedButton(const char* label, float alignment)
{
	ImGuiStyle& style = ImGui::GetStyle();

	const float size = ImGui::CalcTextSize(label).x + style.FramePadding.x * 2.0f;
	const float avail = ImGui::GetContentRegionAvail().x;

	const float offset = (avail - size) * alignment;
	if (offset > 0.0f)
		ImGui::SetCursorPosX(ImGui::GetCursorPosX() + offset);

	return ImGui::Button(label);
}

void Simulator_GUI_imgui::createMenuBar()
{
	bool openpopup = false;

	ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(0.0f, 10.0f));

	if (ImGui::BeginMainMenuBar())
	{
		if (ImGui::BeginMenu("File"))
		{
			if (ImGui::MenuItem("Write scene file", "Ctrl+w"))
				getSimulatorBase()->writeScene();
			ImGui::Separator();
			if (ImGui::MenuItem("Save state", "Ctrl+s"))
				getSimulatorBase()->saveState();
			if (ImGui::MenuItem("Load state", "Ctrl+l"))
				getSimulatorBase()->loadStateDialog();
			ImGui::EndMenu();
		}
		if (ImGui::BeginMenu("Simulation"))
		{
			if (ImGui::MenuItem("Pause/run simulation", "Space"))
				switchPause();
			if (ImGui::MenuItem("Reset simulation", "r"))
				getSimulatorBase()->reset();
			if (ImGui::MenuItem("Single step", "+"))
				getSimulatorBase()->singleTimeStep();
			ImGui::Separator();
			if (ImGui::MenuItem("Print particle info", "i", false, (m_selectedParticles.size() > 0)))
				particleInfo();
			if (ImGui::MenuItem("Rescale scalar field", "m"))
				getSimulatorBase()->determineMinMaxOfScalarField();
			ImGui::EndMenu();
		}
		if (ImGui::BeginMenu("GUI"))
		{
			if (ImGui::MenuItem("V-Sync", "", m_vsync))
			{
				m_vsync = !m_vsync;
				openpopup = true;
			}
			if (ImGui::MenuItem("Alternative camera controls", "", m_alt_camera))
			{
				m_alt_camera = !m_alt_camera;
				MiniGL::setAltCameraMode(m_alt_camera);
			}
			if (ImGui::MenuItem("Scale - 100%", "", m_currentScaleIndex == 0))
			{
				m_currentScaleIndex = 0;
				initStyle();
			}
			if (ImGui::MenuItem("Scale - 125%", "", m_currentScaleIndex == 1))
			{
				m_currentScaleIndex = 1;
				initStyle();
			}
			if (ImGui::MenuItem("Scale - 150%", "", m_currentScaleIndex == 2))
			{
				m_currentScaleIndex = 2;
				initStyle();
			}
			if (ImGui::MenuItem("Scale - 175%", "", m_currentScaleIndex == 3))
			{
				m_currentScaleIndex = 3;
				initStyle();
			}
			if (ImGui::MenuItem("Scale - 200%", "", m_currentScaleIndex == 4))
			{
				m_currentScaleIndex = 4;
				initStyle();
			}
			ImGui::Separator();
			if (ImGui::MenuItem("Show log window", "", m_showLogWindow))
			{
				m_showLogWindow = !m_showLogWindow;
			}
			if (ImGui::MenuItem("Show particle info window", "", m_showParticleInfoWindow))
			{
				m_showParticleInfoWindow = !m_showParticleInfoWindow;
			}
			if (ImGui::MenuItem("Show statistics window", "", m_showStatisticsWindow))
			{
				m_showStatisticsWindow = !m_showStatisticsWindow;
			}
			ImGui::EndMenu();
		}
		ImGui::EndMainMenuBar();
	}

	ImGui::PopStyleVar(1);

	if (openpopup)
	{
		ImGui::OpenPopup("Info");
		openpopup = false;
	}
	bool open = true;
	ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(5.0f, 5.0f));
	ImGui::PushStyleVar(ImGuiStyleVar_WindowTitleAlign, ImVec2(0.5f, 0.5f));
	ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(5.0f, 15.0f));
	ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(10.0f, 10.0f));
	if (ImGui::BeginPopupModal("Info", &open, ImGuiWindowFlags_AlwaysAutoResize))
	{
		ImGui::Text("To turn on/off the vertical sync, \nyou have to restart the simulator.");
		if (alignedButton("Close"))
			ImGui::CloseCurrentPopup();
		ImGui::EndPopup();
	}
	ImGui::PopStyleVar(4);
}

void Simulator_GUI_imgui::createSimulationParameterGUI()
{
	ImGui::SetNextWindowPos(ImVec2(10, 10), ImGuiCond_FirstUseEver);
	ImGui::SetNextWindowSize(ImVec2(390, 900), ImGuiCond_FirstUseEver);

	float alpha = 0.8f;
	if (ImGui::IsWindowDocked())
		alpha = 1.0f;

	ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(0.15f, 0.15f, 0.15f, alpha));

	ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(5.0f, 10.0f));
	ImGui::Begin("Settings");

	ImGui::PushItemWidth(175 * m_scales[m_currentScaleIndex]);

	imguiParameters::createParameterGUI();

	ImGui::PopItemWidth();
	ImGui::End();
	ImGui::PopStyleVar(1);
	ImGui::PopStyleColor(1);

	if (m_showLogWindow)
		m_logWindow->drawWindow(m_fonts2[m_currentScaleIndex]);

	if (m_showParticleInfoWindow)
		drawParticleInfoWindow();

	if (m_showStatisticsWindow)
		drawStatisticsWindow();

	if (m_showColorBar)
		drawColorBar();
}

void Simulator_GUI_imgui::drawColorBar()
{
	Simulation *sim = Simulation::getCurrent();
	SimulatorBase *base = getSimulatorBase();

	// visible fluid models (one color bar per fluid model)
	std::vector<unsigned int> fluids;
	for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
	{
		if (base->getVisible(i) && (base->getScalarField(i).size() > 0))
			fluids.push_back(i);
	}
	if (fluids.empty())
		return;

	// place the color bar in the lower right corner of the 3D view (central node of the dock space)
	ImVec2 areaPos = ImGui::GetMainViewport()->WorkPos;
	ImVec2 areaSize = ImGui::GetMainViewport()->WorkSize;
	ImGuiDockNode *centralNode = ImGui::DockBuilderGetCentralNode(m_dockSpaceId);
	if (centralNode != nullptr)
	{
		areaPos = centralNode->Pos;
		areaSize = centralNode->Size;
	}
	const float scale = m_scales[m_currentScaleIndex];
	const float margin = 10.0f * scale;
	ImGui::SetNextWindowPos(ImVec2(areaPos.x + areaSize.x - margin, areaPos.y + areaSize.y - margin), ImGuiCond_Always, ImVec2(1.0f, 1.0f));
	ImGui::SetNextWindowBgAlpha(0.6f);
	const ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings |
		ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoInputs;
	if (!ImGui::Begin("##colorBar", nullptr, flags))
	{
		ImGui::End();
		return;
	}

	const float barWidth = 220.0f * scale;
	const float barHeight = 14.0f * scale;
	const int numSegments = 64;
	ImDrawList *drawList = ImGui::GetWindowDrawList();
	for (size_t f = 0; f < fluids.size(); f++)
	{
		const unsigned int i = fluids[f];
		FluidModel *model = sim->getFluidModel(i);
		const unsigned int colorMapType = static_cast<unsigned int>(base->getColorMapType(i));
		float const *colorMap = Simulator_OpenGL::getColorMap(colorMapType);

		// title: field (fluid model if there are several)
		std::string title = base->getColorField(i);
		if (sim->numberOfFluidModels() > 1)
			title = model->getId() + ": " + title;
		if (f > 0)
			ImGui::Dummy(ImVec2(0.0f, 4.0f * scale));
		ImGui::TextUnformatted(title.c_str());

		// color of the value t in [0,1] as in the shaders: color map or
		// fluid color (hue) with decreasing saturation (no color map)
		const float hue = 0.61f - 0.1f * static_cast<float>(i);
		auto getColor = [&](const float t) -> ImU32
		{
			float rgb[3];
			if (colorMap != nullptr)
			{
				const int k = std::min(std::max(static_cast<int>(t * 255.0f + 0.5f), 0), 255);
				rgb[0] = colorMap[3 * k]; rgb[1] = colorMap[3 * k + 1]; rgb[2] = colorMap[3 * k + 2];
			}
			else
				MiniGL::hsvToRgb(hue - std::floor(hue), 1.0f - t, 1.0f, rgb);
			return ImGui::GetColorU32(ImVec4(rgb[0], rgb[1], rgb[2], 1.0f));
		};

		const ImVec2 p = ImGui::GetCursorScreenPos();
		for (int s = 0; s < numSegments; s++)
		{
			const float t0 = static_cast<float>(s) / numSegments;
			const float t1 = static_cast<float>(s + 1) / numSegments;
			const ImU32 c0 = getColor(t0);
			const ImU32 c1 = getColor(t1);
			drawList->AddRectFilledMultiColor(ImVec2(p.x + t0 * barWidth, p.y), ImVec2(p.x + t1 * barWidth, p.y + barHeight), c0, c1, c1, c0);
		}
		drawList->AddRect(p, ImVec2(p.x + barWidth, p.y + barHeight), ImGui::GetColorU32(ImVec4(1.0f, 1.0f, 1.0f, 0.5f)));
		ImGui::Dummy(ImVec2(barWidth, barHeight));

		// min, middle and max value below the bar
		const double minValue = static_cast<double>(base->getRenderMinValue(i));
		const double maxValue = static_cast<double>(base->getRenderMaxValue(i));
		char buf[3][32];
		snprintf(buf[0], sizeof(buf[0]), "%.4g", minValue);
		snprintf(buf[1], sizeof(buf[1]), "%.4g", 0.5 * (minValue + maxValue));
		snprintf(buf[2], sizeof(buf[2]), "%.4g", maxValue);
		const float x0 = ImGui::GetCursorPosX();
		ImGui::TextUnformatted(buf[0]);
		ImGui::SameLine(x0 + 0.5f * (barWidth - ImGui::CalcTextSize(buf[1]).x));
		ImGui::TextUnformatted(buf[1]);
		ImGui::SameLine(x0 + barWidth - ImGui::CalcTextSize(buf[2]).x);
		ImGui::TextUnformatted(buf[2]);
	}
	ImGui::End();
}

void Simulator_GUI_imgui::clearPlot()
{
	// data of the current curve (e.g. if another particle or field is chosen)
	m_plotTimes.clear();
	m_plotValues.clear();
}

void Simulator_GUI_imgui::clearAllPlots()
{
	// data of the current and the pinned curves (the pinned curves are kept)
	clearPlot();
	for (PlotSeries &s : m_plotPinned)
	{
		s.times.clear();
		s.values.clear();
	}
}

bool Simulator_GUI_imgui::getPlotValue(Real &value)
{
	return getParticleValue(m_plotFluid, m_plotParticleId, m_plotField, m_plotComponent, value);
}

std::string Simulator_GUI_imgui::getPlotLabel(const int fluid, const unsigned int id, const std::string &fieldName, const int component, const bool withParticle)
{
	Simulation *sim = Simulation::getCurrent();
	std::string label = fieldName;
	std::string prefix;
	if ((fluid >= 0) && (fluid < static_cast<int>(sim->numberOfFluidModels())))
	{
		FluidModel *model = sim->getFluidModel(fluid);
		prefix = model->getId() + " " + std::to_string(id) + ": ";
		for (unsigned int k = 0; k < model->numberOfFields(); k++)
		{
			const FieldDescription &field = model->getField(k);
			if (field.name != fieldName)
				continue;
			if ((field.type == FieldType::Vector3) && (component >= 0) && (component <= 3))
			{
				const char *suffix[] = { ".x", ".y", ".z", " (norm)" };
				label += suffix[component];
			}
			else if ((field.type != FieldType::Scalar) && (field.type != FieldType::UInt))
				label += " (norm)";
			break;
		}
	}
	return withParticle ? prefix + label : label;
}

void Simulator_GUI_imgui::pinCurrentPlot()
{
	// no duplicates
	for (const PlotSeries &s : m_plotPinned)
	{
		if ((s.fluid == m_plotFluid) && (s.id == m_plotParticleId) && (s.field == m_plotField) && (s.component == m_plotComponent))
			return;
	}
	PlotSeries s;
	s.fluid = m_plotFluid;
	s.id = m_plotParticleId;
	s.field = m_plotField;
	s.component = m_plotComponent;
	s.label = getPlotLabel(m_plotFluid, m_plotParticleId, m_plotField, m_plotComponent, true);
	s.times = m_plotTimes;		// keep the data recorded so far
	s.values = m_plotValues;
	m_plotPinned.push_back(std::move(s));
}

bool Simulator_GUI_imgui::getParticleValue(const int fluid, const unsigned int id, const std::string &fieldName, const int component, Real &value)
{
	Simulation *sim = Simulation::getCurrent();
	if ((fluid < 0) || (fluid >= static_cast<int>(sim->numberOfFluidModels())))
		return false;
	FluidModel *model = sim->getFluidModel(fluid);
	if (id >= model->numParticles())
		return false;
	// the index of the particle can change due to sorting -> use the ID
	const unsigned int index = model->getParticleIndex(id);
	if (index >= model->numActiveParticles())
		return false;

	for (unsigned int k = 0; k < model->numberOfFields(); k++)
	{
		const FieldDescription &field = model->getField(k);
		if (field.name != fieldName)
			continue;
		if (field.type == FieldType::Scalar)
			value = *((Real*)field.getFct(index));
		else if (field.type == FieldType::UInt)
			value = static_cast<Real>(*((unsigned int*)field.getFct(index)));
		else if (field.type == FieldType::Vector3)
		{
			Eigen::Map<Vector3r> vec((Real*)field.getFct(index));
			value = ((component >= 0) && (component < 3)) ? vec[component] : vec.norm();
		}
		else if (field.type == FieldType::Vector6)
			value = Eigen::Map<Vector6r>((Real*)field.getFct(index)).norm();
		else if (field.type == FieldType::Matrix3)
			value = Eigen::Map<Matrix3r>((Real*)field.getFct(index)).norm();
		else if (field.type == FieldType::Matrix6)
			value = Eigen::Map<Matrix6r>((Real*)field.getFct(index)).norm();
		else
			return false;
		return true;
	}
	return false;
}

void Simulator_GUI_imgui::recordPlotValue()
{
	// record the plotted value after each simulation step (only if the window is open)
	if (!m_showParticleInfoWindow)
		return;

	const double time = static_cast<double>(TimeManager::getCurrent()->getTime());
	auto append = [time](std::vector<double> &times, std::vector<double> &values, const Real value)
	{
		// limit the memory: if there are too many samples, remove the older half
		const size_t maxSamples = 100000;
		if (values.size() >= maxSamples)
		{
			times.erase(times.begin(), times.begin() + maxSamples / 2);
			values.erase(values.begin(), values.begin() + maxSamples / 2);
		}
		times.push_back(time);
		values.push_back(static_cast<double>(value));
	};

	Real value;
	if (getPlotValue(value))
		append(m_plotTimes, m_plotValues, value);
	for (PlotSeries &s : m_plotPinned)
	{
		if (getParticleValue(s.fluid, s.id, s.field, s.component, value))
			append(s.times, s.values, value);
	}
}

// Section header in the same style as the subgroups of the parameter GUI
// (see imguiParameters::createSubgroupParameters): tree node with yellow text.
// If true is returned, endSubgroup() must be called.
static bool beginSubgroup(const char *label)
{
	ImGui::PushStyleColor(ImGuiCol_Text, ImVec4{ 1.0f, 1.0f, 0.5f, 1.0f });
	const bool open = ImGui::TreeNodeEx(label, ImGuiTreeNodeFlags_DefaultOpen);
	ImGui::PopStyleColor(1);
	return open;
}

static void endSubgroup()
{
	ImGui::TreePop();
}

// Frame around a block of widgets: a table with one cell, an outer border and a light
// background. In contrast to a child window, the table adapts its height to the content
// and items with full width (plots, tables) stay inside the frame.
// If true is returned, endFrame() must be called.
static bool beginFrame(const char *id)
{
	if (!ImGui::BeginTable(id, 1, ImGuiTableFlags_BordersOuter | ImGuiTableFlags_PadOuterX))
		return false;
	ImGui::TableNextRow();
	ImGui::TableSetColumnIndex(0);
	ImGui::TableSetBgColor(ImGuiTableBgTarget_RowBg0, ImGui::GetColorU32(ImVec4(1.0f, 1.0f, 1.0f, 0.03f)));
	ImGui::Dummy(ImVec2(0.0f, 2.0f));
	return true;
}

static void endFrame()
{
	ImGui::Dummy(ImVec2(0.0f, 2.0f));
	ImGui::EndTable();
	// space to the next block
	ImGui::Dummy(ImVec2(0.0f, 10.0f));
}

void Simulator_GUI_imgui::drawParticlePlot()
{
	Simulation *sim = Simulation::getCurrent();

	// list of selected particles (fluid model, ID), limited to keep the combo box usable
	std::vector<std::pair<int, unsigned int>> candidates;
	for (unsigned int i = 0; (i < m_selectedParticles.size()) && (i < sim->numberOfFluidModels()); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; (j < m_selectedParticles[i].size()) && (candidates.size() < 50); j++)
		{
			if (m_selectedParticles[i][j] < model->numActiveParticles())
				candidates.push_back({ static_cast<int>(i), model->getParticleId(m_selectedParticles[i][j]) });
		}
	}
	// current curve: field of a selected particle (pinned curves are shown also without selection)
	const bool hasCurrent = !candidates.empty();
	if (!hasCurrent && m_plotPinned.empty())
		return;

	if (hasCurrent)
	{
		// if the plotted particle is not selected anymore, plot the first selected particle
		auto isCurrent = [this](const std::pair<int, unsigned int> &c) { return (c.first == m_plotFluid) && (c.second == m_plotParticleId); };
		if (std::find_if(candidates.begin(), candidates.end(), isCurrent) == candidates.end())
		{
			m_plotFluid = candidates[0].first;
			m_plotParticleId = candidates[0].second;
			clearPlot();
		}

		// particle
		auto particleLabel = [sim](const std::pair<int, unsigned int> &c) {
			return sim->getFluidModel(c.first)->getId() + " - id: " + std::to_string(c.second);
		};
		if (ImGui::BeginCombo("Particle##plot", particleLabel({ m_plotFluid, m_plotParticleId }).c_str()))
		{
			for (size_t c = 0; c < candidates.size(); c++)
			{
				const bool selected = isCurrent(candidates[c]);
				if (ImGui::Selectable(particleLabel(candidates[c]).c_str(), selected) && !selected)
				{
					m_plotFluid = candidates[c].first;
					m_plotParticleId = candidates[c].second;
					clearPlot();
				}
			}
			ImGui::EndCombo();
		}
		FluidModel *model = sim->getFluidModel(m_plotFluid);

		// field (default: color field of the fluid model)
		const FieldDescription *plotField = nullptr;
		for (unsigned int k = 0; k < model->numberOfFields(); k++)
		{
			if (model->getField(k).name == m_plotField)
				plotField = &model->getField(k);
		}
		if (plotField == nullptr)
		{
			// getField() returns the first field if the name is unknown
			plotField = &model->getField(getSimulatorBase()->getColorField(m_plotFluid));
			m_plotField = plotField->name;
			clearPlot();
		}
		if (ImGui::BeginCombo("Field##plot", m_plotField.c_str()))
		{
			for (unsigned int k = 0; k < model->numberOfFields(); k++)
			{
				const FieldDescription &field = model->getField(k);
				const bool selected = (field.name == m_plotField);
				if (ImGui::Selectable(field.name.c_str(), selected) && !selected)
				{
					m_plotField = field.name;
					clearPlot();
				}
			}
			ImGui::EndCombo();
		}

		// component (vectors), other non-scalar fields are plotted as norm
		if (plotField->type == FieldType::Vector3)
		{
			const char *components[] = { "x", "y", "z", "norm" };
			if (ImGui::Combo("Component##plot", &m_plotComponent, components, 4))
				clearPlot();
		}
		else if ((plotField->type != FieldType::Scalar) && (plotField->type != FieldType::UInt))
			ImGui::TextDisabled("Plotting the norm of the field.");
	}

	// plot with time axis (ImPlot): mouse wheel = zoom, drag = pan, double click = fit
	// several curves: legend with fluid model, particle ID and field
	const bool multipleCurves = !m_plotPinned.empty();
	const std::string currentLabel = hasCurrent ? getPlotLabel(m_plotFluid, m_plotParticleId, m_plotField, m_plotComponent, multipleCurves) : "";
	const std::string yLabel = multipleCurves ? "value" : currentLabel;

	const float height = 220.0f * m_scales[m_currentScaleIndex];
	if (ImPlot::BeginPlot("##particlePlot", ImVec2(-1, height), multipleCurves ? ImPlotFlags_None : ImPlotFlags_NoLegend))
	{
		// auto-fit follows the data while the simulation runs,
		// without it the user can zoom/pan freely
		const ImPlotAxisFlags axisFlags = m_plotAutoFit ? ImPlotAxisFlags_AutoFit : ImPlotAxisFlags_None;
		ImPlot::SetupAxes("time [s]", yLabel.c_str(), axisFlags, axisFlags);
		if (multipleCurves)
			ImPlot::SetupLegend(ImPlotLocation_NorthWest);
		// fixed colors: current curve = first color, pinned curves = following colors.
		// If the current curve is pinned, it is only drawn once (as pinned curve).
		bool currentIsPinned = false;
		for (const PlotSeries &s : m_plotPinned)
		{
			if ((s.fluid == m_plotFluid) && (s.id == m_plotParticleId) && (s.field == m_plotField) && (s.component == m_plotComponent))
				currentIsPinned = true;
		}
		if (hasCurrent && !currentIsPinned && !m_plotValues.empty())
		{
			ImPlot::SetNextLineStyle(ImPlot::GetColormapColor(0));
			ImPlot::PlotLine(currentLabel.c_str(), m_plotTimes.data(), m_plotValues.data(), static_cast<int>(m_plotValues.size()));
		}
		for (size_t k = 0; k < m_plotPinned.size(); k++)
		{
			const PlotSeries &s = m_plotPinned[k];
			if (s.values.empty())
				continue;
			ImPlot::SetNextLineStyle(ImPlot::GetColormapColor(static_cast<int>(k) + 1));
			ImPlot::PlotLine(s.label.c_str(), s.times.data(), s.values.data(), static_cast<int>(s.values.size()));
		}
		ImPlot::EndPlot();
	}

	if (hasCurrent)
	{
		if (m_plotValues.empty())
			ImGui::TextDisabled("No data yet. Values are recorded in each simulation step.");
		else
		{
			const auto minmax = std::minmax_element(m_plotValues.begin(), m_plotValues.end());
			ImGui::Text("current: %.6g", m_plotValues.back());
			ImGui::SameLine();
			ImGui::TextDisabled("  min: %.6g, max: %.6g, %zu steps", *minmax.first, *minmax.second, m_plotValues.size());
		}
	}
	ImGui::Checkbox("Auto-fit##plot", &m_plotAutoFit);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Fit the axes to the data in each frame.\nTurn off to zoom (mouse wheel) and pan (drag) in the plot.");
	ImGui::SameLine();
	ImGui::BeginDisabled(!hasCurrent);
	if (ImGui::Button("Pin##plot"))
		pinCurrentPlot();
	ImGui::EndDisabled();
	if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
		ImGui::SetTooltip("Keep the current curve in the plot and continue recording it, also if the particle\n"
			"is not selected anymore. Then choose another particle or field to compare them.");
	ImGui::SameLine();
	if (ImGui::Button("Clear plot"))
		clearAllPlots();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Remove the recorded data of all curves.");
	ImGui::SameLine();
	bool hasData = !m_plotValues.empty();
	for (const PlotSeries &s : m_plotPinned)
		hasData = hasData || !s.values.empty();
	ImGui::BeginDisabled(!hasData);
	if (ImGui::Button("Export CSV##plot"))
		exportParticlePlotCSV();
	ImGui::EndDisabled();
	if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
		ImGui::SetTooltip("Write the plotted curves (time and value of each curve) to a CSV file.");

	// list of the pinned curves with buttons to remove them
	if (!m_plotPinned.empty())
	{
		ImGui::TextDisabled("Pinned curves:");
		int removeIndex = -1;
		for (size_t k = 0; k < m_plotPinned.size(); k++)
		{
			ImGui::PushID(static_cast<int>(k));
			if (ImGui::SmallButton("x"))
				removeIndex = static_cast<int>(k);
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("Remove this curve.");
			ImGui::SameLine();
			ImGui::TextColored(ImPlot::GetColormapColor(static_cast<int>(k) + 1), "%s", m_plotPinned[k].label.c_str());
			ImGui::PopID();
		}
		if (removeIndex >= 0)
			m_plotPinned.erase(m_plotPinned.begin() + removeIndex);
	}
}

void Simulator_GUI_imgui::drawParticleInfoWindow()
{
	ImGui::SetNextWindowSize(ImVec2(450, 500), ImGuiCond_FirstUseEver);
	if (!ImGui::Begin("Particle info", &m_showParticleInfoWindow))
	{
		ImGui::End();
		return;
	}

	Simulation *sim = Simulation::getCurrent();

	// count selected particles
	size_t numSelected = 0;
	for (unsigned int i = 0; (i < m_selectedParticles.size()) && (i < sim->numberOfFluidModels()); i++)
		numSelected += m_selectedParticles[i].size();
	// showing all fields of thousands of particles is slow and not useful
	const size_t maxParticles = 50;

	// frame 0: simulation time and selection status
	ImGui::Dummy(ImVec2(0.0f, 5.0f));
	if (beginFrame("timeFrame"))
	{
		ImGui::Text("Time: %.6g s", (double)TimeManager::getCurrent()->getTime());
		if (numSelected == 0)
			ImGui::TextDisabled("No particles selected.\nClick on a particle or drag a rectangle to select particles.");
		else if (numSelected > maxParticles)
			ImGui::TextDisabled("%zu particles selected, showing the first %zu.", numSelected, maxParticles);
		else
			ImGui::TextDisabled("%zu particle%s selected", numSelected, (numSelected == 1) ? "" : "s");
		endFrame();
	}

	// frame 1: plot (pinned curves are also shown without selection)
	if (((numSelected > 0) || !m_plotPinned.empty()) && beginFrame("plotFrame"))
	{
		if (beginSubgroup("Plot"))
		{
			drawParticlePlot();
			endSubgroup();
		}
		endFrame();
	}

	if (numSelected == 0)
	{
		ImGui::End();
		return;
	}

	// frame 2: values of the selected particles
	if (!beginFrame("particlesFrame"))
	{
		ImGui::End();
		return;
	}

	const ImGuiTableFlags tableFlags = ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV | ImGuiTableFlags_Resizable;
	const char *fmt = "%.6g";
	size_t shown = 0;
	for (unsigned int i = 0; (i < m_selectedParticles.size()) && (i < sim->numberOfFluidModels()) && (shown < maxParticles); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; (j < m_selectedParticles[i].size()) && (shown < maxParticles); j++, shown++)
		{
			const unsigned int index = m_selectedParticles[i][j];
			if (index >= model->numActiveParticles())
				continue;

			// separator between the particles (not before the first one)
			if (shown > 0)
				ImGui::Separator();

			ImGui::PushID(static_cast<int>(shown));
			const std::string header = model->getId() + " - particle id: " + std::to_string(model->getParticleId(index)) +
				", index: " + std::to_string(index);
			if (!beginSubgroup(header.c_str()))
			{
				ImGui::PopID();
				continue;
			}
			if (ImGui::BeginTable("fields", 2, tableFlags))
			{
				ImGui::TableSetupColumn("Field", ImGuiTableColumnFlags_WidthFixed);
				ImGui::TableSetupColumn("Value", ImGuiTableColumnFlags_WidthStretch);
				for (unsigned int k = 0; k < model->numberOfFields(); k++)
				{
					const FieldDescription &field = model->getField(k);
					ImGui::PushID(static_cast<int>(k));		// unique IDs for the nested tables
					ImGui::TableNextRow();
					ImGui::TableSetColumnIndex(0);
					ImGui::TextUnformatted(field.name.c_str());
					ImGui::TableSetColumnIndex(1);

					// print a vector/matrix with the given number of rows and columns as
					// nested table so that the components are aligned
					auto printMatrix = [fmt](const Real *data, const int rows, const int cols) {
						if (!ImGui::BeginTable("matrix", cols, ImGuiTableFlags_SizingStretchSame))
							return;
						for (int r = 0; r < rows; r++)
						{
							ImGui::TableNextRow();
							for (int c = 0; c < cols; c++)
							{
								ImGui::TableSetColumnIndex(c);
								// Eigen matrices are stored column-major
								ImGui::Text(fmt, (double)data[c * rows + r]);
							}
						}
						ImGui::EndTable();
					};

					if (field.type == FieldType::Scalar)
						ImGui::Text(fmt, (double)*((Real*)field.getFct(index)));
					else if (field.type == FieldType::UInt)
						ImGui::Text("%u", *((unsigned int*)field.getFct(index)));
					else if (field.type == FieldType::Vector3)
					{
						// components and length as 4th column
						Eigen::Map<Vector3r> vec((Real*)field.getFct(index));
						const Real values[4] = { vec[0], vec[1], vec[2], vec.norm() };
						if (ImGui::BeginTable("vector", 4, ImGuiTableFlags_SizingStretchSame))
						{
							ImGui::TableNextRow();
							for (int c = 0; c < 3; c++)
							{
								ImGui::TableSetColumnIndex(c);
								ImGui::Text(fmt, (double)values[c]);
							}
							ImGui::TableSetColumnIndex(3);
							ImGui::TextDisabled("|v| = %.6g", (double)values[3]);
							ImGui::EndTable();
						}
					}
					else if (field.type == FieldType::Vector6)
					{
						Eigen::Map<Vector6r> vec((Real*)field.getFct(index));
						printMatrix(vec.data(), 1, 6);
					}
					else if (field.type == FieldType::Matrix3)
						printMatrix((Real*)field.getFct(index), 3, 3);
					else if (field.type == FieldType::Matrix6)
						printMatrix((Real*)field.getFct(index), 6, 6);
					else
						ImGui::TextDisabled("-");
					ImGui::PopID();
				}

				// neighborhood (only if the neighbors are shown, see Visualization > Neighbors)
				const NeighborInfo *info = getNeighborInfo(i, j);
				if (info != nullptr)
				{
					const Real diameter = static_cast<Real>(2.0) * sim->getParticleRadius();
					ImGui::TableNextRow();
					ImGui::TableSetColumnIndex(0);
					ImGui::TextUnformatted("neighbors");
					ImGui::TableSetColumnIndex(1);
					ImGui::Text("fluid: %u, boundary: %u", info->numFluidNeighbors, info->numBoundaryNeighbors);
					if (ImGui::IsItemHovered())
						ImGui::SetTooltip("Particles within the support radius (without the particle itself).\n"
							"Boundary particles are only counted for the boundary handling method Akinci2012.");
					ImGui::TableNextRow();
					ImGui::TableSetColumnIndex(0);
					ImGui::TextUnformatted("min. distance");
					ImGui::TableSetColumnIndex(1);
					if (info->numFluidNeighbors + info->numBoundaryNeighbors > 0)
						ImGui::Text("%.6g (%.3g particle diameters)", (double)info->minDistance, (double)(info->minDistance / diameter));
					else
						ImGui::TextDisabled("-");
				}
				ImGui::EndTable();
			}
			endSubgroup();
			ImGui::PopID();
		}
	}
	endFrame();
	ImGui::End();
}

//////////////////////////////////////////////////////////////////////////
// time step callback, statistics and stop conditions
//////////////////////////////////////////////////////////////////////////

void Simulator_GUI_imgui::timeStepCallback()
{
	// particle plot: only if the particle info window is open (checked in recordPlotValue)
	recordPlotValue();
	// trajectories: only if they are shown
	recordTrajectories();

	// statistics are only computed if they are needed: for the statistics window
	// (while it is open or if recording in background is enabled) or for the active stop conditions
	const bool record = m_showStatisticsWindow || m_statRecordInBackground;
	StatisticsRequest request;
	request.invalid = record || m_stopOnInvalid;
	request.velocity = record || m_stopOnVelocity;
	request.density = record || m_stopOnDensityError;
	if (!request.invalid && !request.velocity && !request.density)
		return;

	Simulation *sim = Simulation::getCurrent();
	std::vector<FluidStatistics> stats(sim->numberOfFluidModels());
	for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
		computeFluidStatistics(i, request, stats[i]);
	if (record)
		recordStatistics(stats);
	checkStopConditions(stats);
}

void Simulator_GUI_imgui::computeFluidStatistics(const unsigned int fluidModelIndex, const StatisticsRequest &request, FluidStatistics &stats)
{
	FluidModel *model = Simulation::getCurrent()->getFluidModel(fluidModelIndex);
	const int n = static_cast<int>(model->numActiveParticles());
	const Real density0 = model->getDensity0();
	const bool computeDensity = request.density && (density0 > 0);

	stats = FluidStatistics();
	stats.numParticles = static_cast<unsigned int>(n);
	Real sumDensityError = 0;
	Real maxVelocity2 = 0;

	// parallel loop: each thread computes its own statistics which are merged afterwards
	// (MSVC only supports OpenMP 2.0, i.e. no min/max reductions)
	#pragma omp parallel default(shared)
	{
		unsigned int numInvalid = 0;
		unsigned int firstInvalidIndex = 0;
		Real localSumDensityError = 0;
		Real localMaxDensityError = 0;
		unsigned int localMaxDensityErrorIndex = 0;
		Real localMaxVelocity2 = 0;
		unsigned int localMaxVelocityIndex = 0;

		#pragma omp for schedule(static)
		for (int i = 0; i < n; i++)
		{
			const unsigned int ui = static_cast<unsigned int>(i);
			if (request.invalid)
			{
				if (!model->getPosition(ui).allFinite() || !model->getVelocity(ui).allFinite() ||
					!std::isfinite(model->getDensity(ui)))
				{
					// static schedule: the first invalid particle of a thread has its smallest index
					if (numInvalid == 0)
						firstInvalidIndex = ui;
					numInvalid++;
					continue;		// invalid particles would spoil the other statistics
				}
			}

			if (request.velocity)
			{
				const Real v2 = model->getVelocity(ui).squaredNorm();
				if (v2 > localMaxVelocity2)
				{
					localMaxVelocity2 = v2;
					localMaxVelocityIndex = ui;
				}
			}

			// compression (as in the pressure solvers only rho > rho0 counts as error)
			if (computeDensity)
			{
				const Real density = model->getDensity(ui);
				if (density > density0)
				{
					const Real err = (density - density0) / density0;
					localSumDensityError += err;
					if (err > localMaxDensityError)
					{
						localMaxDensityError = err;
						localMaxDensityErrorIndex = ui;
					}
				}
			}
		}

		#pragma omp critical (fluidStatistics)
		{
			if ((numInvalid > 0) && ((stats.numInvalid == 0) || (firstInvalidIndex < stats.firstInvalidIndex)))
				stats.firstInvalidIndex = firstInvalidIndex;
			stats.numInvalid += numInvalid;
			sumDensityError += localSumDensityError;
			if (localMaxDensityError > stats.maxDensityError)
			{
				stats.maxDensityError = localMaxDensityError;
				stats.maxDensityErrorIndex = localMaxDensityErrorIndex;
			}
			if (localMaxVelocity2 > maxVelocity2)
			{
				maxVelocity2 = localMaxVelocity2;
				stats.maxVelocityIndex = localMaxVelocityIndex;
			}
		}
	}

	stats.maxVelocity = sqrt(maxVelocity2);
	const unsigned int numValid = stats.numParticles - stats.numInvalid;
	if (numValid > 0)
		stats.avgDensityError = sumDensityError / static_cast<Real>(numValid);
}

// Add the values of all read-only numeric parameters of a parameter object, e.g. the
// number of iterations of a solver. Name: prefix + last part of the group + label
static void addSolverOutputs(GenParam::ParameterObject *obj, const std::string &prefix,
	std::vector<std::string> &names, std::vector<double> &values)
{
	if (obj == nullptr)
		return;
	for (unsigned int k = 0; k < obj->numParameters(); k++)
	{
		GenParam::ParameterBase *param = obj->getParameter(k);
		if (!param->getReadOnly())
			continue;
		double value = 0.0;
		switch (param->getType())
		{
		case GenParam::ParameterBase::UINT32: value = static_cast<double>(static_cast<GenParam::Parameter<unsigned int>*>(param)->getValue()); break;
		case GenParam::ParameterBase::INT32: value = static_cast<double>(static_cast<GenParam::Parameter<int>*>(param)->getValue()); break;
		case GenParam::ParameterBase::FLOAT: value = static_cast<double>(static_cast<GenParam::Parameter<float>*>(param)->getValue()); break;
		case GenParam::ParameterBase::DOUBLE: value = static_cast<GenParam::Parameter<double>*>(param)->getValue(); break;
		default: continue;
		}
		std::string group = param->getGroup();
		const size_t pos = group.find_last_of('|');
		if (pos != std::string::npos)
			group = group.substr(pos + 1);
		names.push_back(prefix + (group.empty() ? "" : group + ": ") + param->getLabel());
		values.push_back(value);
	}
}

void Simulator_GUI_imgui::recordStatistics(const std::vector<FluidStatistics> &stats)
{
	Simulation *sim = Simulation::getCurrent();
	std::vector<std::string> names;
	std::vector<double> values;

	Real maxVelocity = 0;
	unsigned int numInvalid = 0;
	for (size_t i = 0; i < stats.size(); i++)
	{
		if (stats[i].maxVelocity > maxVelocity)
			maxVelocity = stats[i].maxVelocity;
		numInvalid += stats[i].numInvalid;
	}

	// global quantities
	const Real dt = TimeManager::getCurrent()->getTimeStepSize();
	const Real diameter = static_cast<Real>(2.0) * sim->getParticleRadius();
	names.push_back("Time step size [s]");		values.push_back(dt);
	names.push_back("CFL number");				values.push_back((diameter > 0) ? dt * maxVelocity / diameter : 0.0);
	names.push_back("Invalid particles (NaN/Inf)");	values.push_back(numInvalid);
	const size_t firstSolverOutput = names.size();
	addSolverOutputs((GenParam::ParameterObject*) sim->getTimeStep(), "", names, values);
	const size_t endSolverOutput = names.size();

	// quantities of the fluid models (name prefix only if there are several fluid models)
	size_t firstAvgDensityError = names.size();
	for (unsigned int i = 0; (i < stats.size()) && (i < sim->numberOfFluidModels()); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		const std::string prefix = (sim->numberOfFluidModels() > 1) ? model->getId() + ": " : "";
		if (i == 0)
			firstAvgDensityError = names.size();
		names.push_back(prefix + "Avg. density error [%]");	values.push_back(100.0 * stats[i].avgDensityError);
		names.push_back(prefix + "Max. density error [%]");	values.push_back(100.0 * stats[i].maxDensityError);
		names.push_back(prefix + "Max. velocity [m/s]");		values.push_back(stats[i].maxVelocity);
		names.push_back(prefix + "Particles");				values.push_back(stats[i].numParticles);
		addSolverOutputs((GenParam::ParameterObject*) model->getViscosityBase(), prefix, names, values);
		addSolverOutputs((GenParam::ParameterObject*) model->getSurfaceTensionBase(), prefix, names, values);
		addSolverOutputs((GenParam::ParameterObject*) model->getVorticityBase(), prefix, names, values);
		addSolverOutputs((GenParam::ParameterObject*) model->getDragBase(), prefix, names, values);
		addSolverOutputs((GenParam::ParameterObject*) model->getElasticityBase(), prefix, names, values);
	}

	// the set of quantities changed (e.g. other solver) -> start a new recording
	if (names != m_statNames)
	{
		m_statNames = names;
		m_statValues.clear();
		m_statValues.resize(names.size());
		clearStatistics();

		// default plots: time step size, solver outputs (e.g. iterations), avg. density error
		if (m_statPlotDefaults)
		{
			m_statPlotDefaults = false;
			m_statPlotted.insert(names[0]);
			for (size_t k = firstSolverOutput; k < endSolverOutput; k++)
				m_statPlotted.insert(names[k]);
			if (firstAvgDensityError < names.size())
				m_statPlotted.insert(names[firstAvgDensityError]);
		}
	}

	// limit the memory: if there are too many samples, remove the older half
	const size_t maxSamples = 100000;
	if (m_statTimes.size() >= maxSamples)
	{
		m_statTimes.erase(m_statTimes.begin(), m_statTimes.begin() + maxSamples / 2);
		for (size_t k = 0; k < m_statValues.size(); k++)
		{
			m_statValues[k].erase(m_statValues[k].begin(), m_statValues[k].begin() + maxSamples / 2);
			// min/max of the remaining samples (rare, so a full update is fine)
			const auto minmax = std::minmax_element(m_statValues[k].begin(), m_statValues[k].end());
			m_statMin[k] = *minmax.first;
			m_statMax[k] = *minmax.second;
		}
	}
	m_statTimes.push_back(static_cast<double>(TimeManager::getCurrent()->getTime()));
	for (size_t k = 0; k < values.size(); k++)
	{
		m_statValues[k].push_back(values[k]);
		// running min/max, so that the window does not have to scan all samples in each frame
		if (values[k] < m_statMin[k]) m_statMin[k] = values[k];
		if (values[k] > m_statMax[k]) m_statMax[k] = values[k];
	}
}

void Simulator_GUI_imgui::clearStatistics()
{
	m_statTimes.clear();
	for (size_t k = 0; k < m_statValues.size(); k++)
		m_statValues[k].clear();
	m_statMin.assign(m_statValues.size(), std::numeric_limits<double>::max());
	m_statMax.assign(m_statValues.size(), -std::numeric_limits<double>::max());
}

std::string Simulator_GUI_imgui::getCSVFileName(const std::string &defaultName)
{
	const std::string outputPath = FileSystem::normalizePath(m_simulatorBase->getOutputPath());
	FileSystem::makeDirs(outputPath);
#ifdef USE_NFD_FILE_DIALOG
	// empty string if the dialog was canceled
	return m_simulatorBase->saveFileDialog(outputPath, defaultName, "CSV files", "csv");
#else
	return FileSystem::normalizePath(outputPath + "/" + defaultName);
#endif
}

// CSV column name: quoted, quotes in the name are doubled
static std::string csvName(const std::string &name)
{
	std::string result = "\"";
	for (const char c : name)
	{
		if (c == '"')
			result += "\"\"";
		else
			result += c;
	}
	return result + "\"";
}

// valid file name: replace characters which are not allowed in file names
static std::string toFileName(std::string name)
{
	for (char &c : name)
	{
		if (!std::isalnum(static_cast<unsigned char>(c)) && (c != '-') && (c != '.'))
			c = '_';
	}
	return name;
}

void Simulator_GUI_imgui::exportParticlePlotCSV()
{
	// all curves with data: the current curve and the pinned curves
	struct Curve { std::string label; const std::vector<double> *times; const std::vector<double> *values; };
	std::vector<Curve> curves;
	const bool withParticle = !m_plotPinned.empty();
	// the current curve is only exported once if it is pinned
	bool currentIsPinned = false;
	for (const PlotSeries &s : m_plotPinned)
	{
		if ((s.fluid == m_plotFluid) && (s.id == m_plotParticleId) && (s.field == m_plotField) && (s.component == m_plotComponent))
			currentIsPinned = true;
	}
	if (!currentIsPinned && !m_plotValues.empty() && (m_plotFluid >= 0) && (m_plotFluid < static_cast<int>(Simulation::getCurrent()->numberOfFluidModels())))
		curves.push_back({ getPlotLabel(m_plotFluid, m_plotParticleId, m_plotField, m_plotComponent, withParticle), &m_plotTimes, &m_plotValues });
	for (const PlotSeries &s : m_plotPinned)
	{
		if (!s.values.empty())
			curves.push_back({ s.label, &s.times, &s.values });
	}
	if (curves.empty())
		return;

	// one curve: name with particle and field, several curves: generic name
	std::string defaultName = "particle_plot.csv";
	if ((curves.size() == 1) && (m_plotPinned.empty()))
		defaultName = toFileName("particle_" + Simulation::getCurrent()->getFluidModel(m_plotFluid)->getId() +
			"_id" + std::to_string(m_plotParticleId) + "_" + curves[0].label) + ".csv";
	const std::string fileName = getCSVFileName(defaultName);
	if (fileName.empty())
		return;

	std::ofstream file(fileName);
	if (!file.is_open())
	{
		LOG_ERR << "Cannot write file: " << fileName;
		return;
	}
	file << std::setprecision(10);
	if (curves.size() == 1)
	{
		// one curve: time; value
		if (!withParticle)
			file << "# " << Simulation::getCurrent()->getFluidModel(m_plotFluid)->getId() << ", particle id: " << m_plotParticleId << "\n";
		file << csvName("time [s]") << ";" << csvName(curves[0].label) << "\n";
		for (size_t i = 0; i < curves[0].values->size(); i++)
			file << (*curves[0].times)[i] << ";" << (*curves[0].values)[i] << "\n";
	}
	else
	{
		// several curves (possibly recorded in different time intervals):
		// a time and a value column for each curve, shorter columns are left empty
		size_t maxRows = 0;
		for (size_t c = 0; c < curves.size(); c++)
		{
			file << (c > 0 ? ";" : "") << csvName("time [s] (" + curves[c].label + ")") << ";" << csvName(curves[c].label);
			maxRows = std::max(maxRows, curves[c].values->size());
		}
		file << "\n";
		for (size_t i = 0; i < maxRows; i++)
		{
			for (size_t c = 0; c < curves.size(); c++)
			{
				if (c > 0)
					file << ";";
				if (i < curves[c].values->size())
					file << (*curves[c].times)[i] << ";" << (*curves[c].values)[i];
				else
					file << ";";
			}
			file << "\n";
		}
	}
	file.close();
	LOG_INFO << "Plot data written to: " << fileName;
}

void Simulator_GUI_imgui::exportStatisticsCSV()
{
	if (m_statTimes.empty())
		return;
	const std::string fileName = getCSVFileName("statistics.csv");
	if (fileName.empty())
		return;

	std::ofstream file(fileName);
	if (!file.is_open())
	{
		LOG_ERR << "Cannot write file: " << fileName;
		return;
	}
	file << std::setprecision(10);
	file << csvName("time [s]");
	for (size_t k = 0; k < m_statNames.size(); k++)
		file << ";" << csvName(m_statNames[k]);
	file << "\n";
	for (size_t i = 0; i < m_statTimes.size(); i++)
	{
		file << m_statTimes[i];
		for (size_t k = 0; k < m_statValues.size(); k++)
			file << ";" << ((i < m_statValues[k].size()) ? m_statValues[k][i] : 0.0);
		file << "\n";
	}
	file.close();
	LOG_INFO << "Statistics written to: " << fileName;
}

void Simulator_GUI_imgui::drawStatisticsWindow()
{
	ImGui::SetNextWindowSize(ImVec2(500, 700), ImGuiCond_FirstUseEver);
	if (!ImGui::Begin("Simulation statistics", &m_showStatisticsWindow))
	{
		ImGui::End();
		return;
	}

	ImGui::Dummy(ImVec2(0.0f, 5.0f));
	if (beginFrame("statsInfoFrame"))
	{
		ImGui::Text("Time: %.6g s", (double)TimeManager::getCurrent()->getTime());
		ImGui::TextDisabled("%zu steps recorded", m_statTimes.size());
		ImGui::Checkbox("Record in background##stats", &m_statRecordInBackground);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Also record the statistics while this window is closed, so that the\n"
				"history is available when a problem is noticed (costs some time in each step).");
		endFrame();
	}

	if (m_statNames.empty() || m_statTimes.empty())
	{
		ImGui::TextDisabled("No data yet. The statistics are recorded in each simulation step\nwhile this window is open (or always if \"Record in background\" is enabled).");
		ImGui::Dummy(ImVec2(0.0f, 10.0f));
		drawHistogramFrame();		// the histogram does not need recorded data
		ImGui::End();
		return;
	}

	// frame 1: current values, min/max and the selection of the plotted quantities
	if (beginFrame("statsValuesFrame"))
	{
		if (beginSubgroup("Values"))
		{
			const ImGuiTableFlags tableFlags = ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV | ImGuiTableFlags_Resizable;
			if (ImGui::BeginTable("statsTable", 5, tableFlags))
			{
				ImGui::TableSetupColumn("Plot", ImGuiTableColumnFlags_WidthFixed);
				ImGui::TableSetupColumn("Quantity", ImGuiTableColumnFlags_WidthStretch, 2.0f);
				ImGui::TableSetupColumn("Current", ImGuiTableColumnFlags_WidthStretch, 1.0f);
				ImGui::TableSetupColumn("Min.", ImGuiTableColumnFlags_WidthStretch, 1.0f);
				ImGui::TableSetupColumn("Max.", ImGuiTableColumnFlags_WidthStretch, 1.0f);
				ImGui::TableHeadersRow();
				for (size_t k = 0; k < m_statNames.size(); k++)
				{
					const std::vector<double> &v = m_statValues[k];
					if (v.empty())
						continue;
					ImGui::PushID(static_cast<int>(k));
					ImGui::TableNextRow();
					ImGui::TableSetColumnIndex(0);
					bool plotted = (m_statPlotted.find(m_statNames[k]) != m_statPlotted.end());
					if (ImGui::Checkbox("##plot", &plotted))
					{
						if (plotted)
							m_statPlotted.insert(m_statNames[k]);
						else
							m_statPlotted.erase(m_statNames[k]);
					}
					ImGui::TableSetColumnIndex(1);
					ImGui::TextUnformatted(m_statNames[k].c_str());
					ImGui::TableSetColumnIndex(2);
					ImGui::Text("%.6g", v.back());
					ImGui::TableSetColumnIndex(3);
					ImGui::TextDisabled("%.6g", m_statMin[k]);
					ImGui::TableSetColumnIndex(4);
					ImGui::TextDisabled("%.6g", m_statMax[k]);
					ImGui::PopID();
				}
				ImGui::EndTable();
			}
			ImGui::TextDisabled("Density error: average/maximal compression (rho-rho0)/rho0 of the\n"
				"densities computed by the solver in the last step.");
			endSubgroup();
		}
		endFrame();
	}

	// frame 2: plots of the selected quantities with a common time axis
	if (beginFrame("statsPlotFrame"))
	{
		if (beginSubgroup("Plots"))
		{
			std::vector<size_t> plotted;
			for (size_t k = 0; k < m_statNames.size(); k++)
			{
				if (m_statPlotted.find(m_statNames[k]) != m_statPlotted.end())
					plotted.push_back(k);
			}

			if (plotted.empty())
				ImGui::TextDisabled("Select the quantities to plot in the table above.");
			else
			{
				const float height = 150.0f * m_scales[m_currentScaleIndex];
				const int rows = static_cast<int>(plotted.size());
				if (ImPlot::BeginSubplots("##statsPlots", rows, 1, ImVec2(-1, height * rows), ImPlotSubplotFlags_LinkAllX))
				{
					const ImPlotAxisFlags axisFlags = m_statAutoFit ? ImPlotAxisFlags_AutoFit : ImPlotAxisFlags_None;
					for (size_t p = 0; p < plotted.size(); p++)
					{
						const size_t k = plotted[p];
						if (ImPlot::BeginPlot(m_statNames[k].c_str(), ImVec2(), ImPlotFlags_NoLegend))
						{
							// time label only below the last plot
							const char *xLabel = (p + 1 == plotted.size()) ? "time [s]" : nullptr;
							ImPlot::SetupAxes(xLabel, nullptr, axisFlags, axisFlags);
							ImPlot::PlotLine(m_statNames[k].c_str(), m_statTimes.data(), m_statValues[k].data(),
								static_cast<int>(m_statTimes.size()));
							ImPlot::EndPlot();
						}
					}
					ImPlot::EndSubplots();
				}
			}

			ImGui::Checkbox("Auto-fit##stats", &m_statAutoFit);
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("Fit the axes to the data in each frame.\nTurn off to zoom (mouse wheel) and pan (drag) in the plots.");
			ImGui::SameLine();
			if (ImGui::Button("Clear##stats"))
				clearStatistics();
			ImGui::SameLine();
			if (ImGui::Button("Export CSV##stats"))
				exportStatisticsCSV();
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("Write all recorded quantities (not only the plotted ones) to a CSV file.");
			endSubgroup();
		}
		endFrame();
	}

	// frame 3: histogram of the color field
	drawHistogramFrame();

	ImGui::End();
}

//////////////////////////////////////////////////////////////////////////
// histogram of the color field
//////////////////////////////////////////////////////////////////////////

void Simulator_GUI_imgui::updateHistogram()
{
	Simulation *sim = Simulation::getCurrent();
	SimulatorBase *base = getSimulatorBase();
	if ((m_histFluid < 0) || (m_histFluid >= static_cast<int>(sim->numberOfFluidModels())))
		m_histFluid = 0;
	if (sim->numberOfFluidModels() == 0)
		return;
	const unsigned int fluid = static_cast<unsigned int>(m_histFluid);
	FluidModel *model = sim->getFluidModel(fluid);

	// only recompute if something changed (the field is updated once per render update)
	const Vector4r clipPlane = getClipPlane();
	const Real clipSlab = getClipSlab();
	const bool useClip = m_histVisibleOnly && m_clipEnabled;
	std::ostringstream key;
	key << TimeManager::getCurrent()->getTime() << "|" << fluid << "|" << m_histBins << "|" << m_histShaderRange << "|"
		<< m_histSelectedOnly << "|" << useClip << "|" << base->getColorField(fluid) << "|" << model->numActiveParticles();
	if (useClip)
		key << "|" << clipPlane.transpose() << "|" << clipSlab;
	if (m_histShaderRange)
		key << "|" << base->getRenderMinValue(fluid) << "|" << base->getRenderMaxValue(fluid);
	if ((key.str() == m_histKey) && (!m_histSelectedOnly || (m_selectedParticles == m_histSelection)))
		return;
	m_histKey = key.str();
	m_histSelection = m_histSelectedOnly ? m_selectedParticles : std::vector<std::vector<unsigned int>>();

	m_histCenters.clear();
	m_histCounts.clear();
	m_histNumValues = 0;
	m_histNumBelow = 0;
	m_histNumAbove = 0;

	// values of the color field (same values as used for the color-coding)
	if (base->getScalarField(fluid).size() < model->numActiveParticles())
		base->updateScalarField();
	const std::vector<float> &field = base->getScalarField(fluid);
	const unsigned int n = std::min(model->numActiveParticles(), static_cast<unsigned int>(field.size()));

	// considered particles: all or the selected ones, optionally only the visible ones (clipping plane)
	std::vector<double> values;
	auto addParticle = [&](const unsigned int i)
	{
		if ((i >= n) || !std::isfinite(field[i]))
			return;
		if (useClip && Selection::isClipped(model->getPosition(i), &clipPlane, clipSlab))
			return;
		values.push_back(static_cast<double>(field[i]));
	};
	if (m_histSelectedOnly)
	{
		if (fluid < m_selectedParticles.size())
		{
			for (size_t j = 0; j < m_selectedParticles[fluid].size(); j++)
				addParticle(m_selectedParticles[fluid][j]);
		}
	}
	else
	{
		values.reserve(n);
		for (unsigned int i = 0; i < n; i++)
			addParticle(i);
	}
	if (values.empty())
		return;

	// statistics of the values
	double sum = 0.0, sum2 = 0.0;
	m_histMin = values[0];
	m_histMax = values[0];
	for (const double v : values)
	{
		sum += v;
		sum2 += v * v;
		if (v < m_histMin) m_histMin = v;
		if (v > m_histMax) m_histMax = v;
	}
	m_histNumValues = values.size();
	m_histMean = sum / static_cast<double>(values.size());
	m_histStdDev = sqrt(std::max(sum2 / static_cast<double>(values.size()) - m_histMean * m_histMean, 0.0));

	// range of the bins: min/max of the data or the range of the color map
	double rangeMin = m_histShaderRange ? static_cast<double>(base->getRenderMinValue(fluid)) : m_histMin;
	double rangeMax = m_histShaderRange ? static_cast<double>(base->getRenderMaxValue(fluid)) : m_histMax;
	if (rangeMax < rangeMin)
		std::swap(rangeMin, rangeMax);
	if (rangeMax - rangeMin <= 1.0e-12 * std::max(std::abs(rangeMin), 1.0))
	{
		// all values are equal -> one bin around the value
		rangeMin -= 0.5;
		rangeMax += 0.5;
	}
	const int bins = std::max(m_histBins, 1);
	m_histBinWidth = (rangeMax - rangeMin) / static_cast<double>(bins);
	m_histCenters.resize(bins);
	m_histCounts.assign(bins, 0.0);
	for (int b = 0; b < bins; b++)
		m_histCenters[b] = rangeMin + (b + 0.5) * m_histBinWidth;
	for (const double v : values)
	{
		if (v < rangeMin)
			m_histNumBelow++;
		else if (v > rangeMax)
			m_histNumAbove++;
		else
		{
			int b = static_cast<int>((v - rangeMin) / m_histBinWidth);
			if (b >= bins)		// v == rangeMax
				b = bins - 1;
			m_histCounts[b] += 1.0;
		}
	}
}

void Simulator_GUI_imgui::drawHistogramFrame()
{
	Simulation *sim = Simulation::getCurrent();
	if (sim->numberOfFluidModels() == 0)
		return;
	if (!beginFrame("histogramFrame"))
		return;
	if (!beginSubgroup("Color field histogram"))
	{
		endFrame();
		return;
	}

	if (ImGui::Checkbox("Enable##hist", &m_histEnabled))
		m_histKey.clear();		// recompute when enabled again
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Compute and show the histogram of the color field.\n"
			"It is recomputed in each render update while the simulation is running.");
	if (!m_histEnabled)
	{
		endSubgroup();
		endFrame();
		return;
	}

	if ((m_histFluid < 0) || (m_histFluid >= static_cast<int>(sim->numberOfFluidModels())))
		m_histFluid = 0;

	// settings
	if (sim->numberOfFluidModels() > 1)
	{
		if (ImGui::BeginCombo("Fluid model##hist", sim->getFluidModel(m_histFluid)->getId().c_str()))
		{
			for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
			{
				if (ImGui::Selectable(sim->getFluidModel(i)->getId().c_str(), static_cast<int>(i) == m_histFluid))
					m_histFluid = static_cast<int>(i);
			}
			ImGui::EndCombo();
		}
	}
	ImGui::SliderInt("Bins##hist", &m_histBins, 5, 200);
	ImGui::Checkbox("Color map range##hist", &m_histShaderRange);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Use the min./max. value of the color map (shader) as range of the histogram\n"
			"instead of the min./max. value of the data. Values outside are counted separately.");
	ImGui::SameLine();
	ImGui::Checkbox("Log. scale##hist", &m_histLogScale);
	ImGui::Checkbox("Selected particles only##hist", &m_histSelectedOnly);
	ImGui::SameLine();
	ImGui::Checkbox("Visible only##hist", &m_histVisibleOnly);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Ignore the particles which are hidden by the clipping plane.");

	updateHistogram();

	SimulatorBase *base = getSimulatorBase();
	const std::string &fieldName = base->getColorField(static_cast<unsigned int>(m_histFluid));
	if (m_histCounts.empty())
		ImGui::TextDisabled("No values (no particles or no selected particles).");
	else
	{
		const float height = 220.0f * m_scales[m_currentScaleIndex];
		if (ImPlot::BeginPlot("##histogram", ImVec2(-1, height), ImPlotFlags_NoLegend))
		{
			ImPlot::SetupAxes(fieldName.c_str(), "particles", ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
			if (m_histLogScale)
				ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
			ImPlot::PlotBars(fieldName.c_str(), m_histCenters.data(), m_histCounts.data(),
				static_cast<int>(m_histCounts.size()), m_histBinWidth);
			ImPlot::EndPlot();
		}
		ImGui::Text("%zu values", m_histNumValues);
		ImGui::SameLine();
		ImGui::TextDisabled("  mean: %.6g, std. dev.: %.6g", m_histMean, m_histStdDev);
		ImGui::TextDisabled("min: %.6g, max: %.6g", m_histMin, m_histMax);
		if (m_histShaderRange && (m_histNumBelow + m_histNumAbove > 0))
			ImGui::TextDisabled("outside of the color map range: %zu below, %zu above", m_histNumBelow, m_histNumAbove);
		ImGui::TextDisabled("Vector fields: norm, matrix fields: norm (as for the coloring).");
	}

	endSubgroup();
	endFrame();
}

void Simulator_GUI_imgui::checkStopConditions(const std::vector<FluidStatistics> &stats)
{
	if (!stopConditionsActive())
		return;

	Simulation *sim = Simulation::getCurrent();
	int fluid = -1;
	unsigned int index = 0;
	std::ostringstream reason;

	// 1. invalid values (NaN/Inf)
	if (m_stopOnInvalid)
	{
		for (unsigned int i = 0; (i < stats.size()) && (fluid == -1); i++)
		{
			if (stats[i].numInvalid > 0)
			{
				fluid = static_cast<int>(i);
				index = stats[i].firstInvalidIndex;
				reason << stats[i].numInvalid << " particle(s) with invalid values (NaN/Inf)";
				m_stopOnInvalid = false;
			}
		}
	}

	// 2. velocity threshold: particle with the maximal velocity of all fluid models
	if ((fluid == -1) && m_stopOnVelocity)
	{
		Real maxVelocity = static_cast<Real>(m_stopMaxVelocity);
		for (unsigned int i = 0; i < stats.size(); i++)
		{
			if (stats[i].maxVelocity > maxVelocity)
			{
				maxVelocity = stats[i].maxVelocity;
				fluid = static_cast<int>(i);
				index = stats[i].maxVelocityIndex;
			}
		}
		if (fluid != -1)
		{
			reason << "velocity " << maxVelocity << " m/s > " << m_stopMaxVelocity << " m/s";
			m_stopOnVelocity = false;
		}
	}

	// 3. density error threshold: particle with the maximal compression
	if ((fluid == -1) && m_stopOnDensityError)
	{
		Real maxError = static_cast<Real>(0.01 * m_stopMaxDensityError);
		for (unsigned int i = 0; i < stats.size(); i++)
		{
			if (stats[i].maxDensityError > maxError)
			{
				maxError = stats[i].maxDensityError;
				fluid = static_cast<int>(i);
				index = stats[i].maxDensityErrorIndex;
			}
		}
		if (fluid != -1)
		{
			reason << "density error " << 100.0 * maxError << "% > " << m_stopMaxDensityError << "%";
			m_stopOnDensityError = false;
		}
	}

	if (fluid == -1)
		return;

	// pause the simulation (the remaining steps of this render update are skipped)
	m_simulatorBase->setValue(SimulatorBase::PAUSE, true);

	FluidModel *model = sim->getFluidModel(fluid);
	selectSingleParticle(static_cast<unsigned int>(fluid), index);
	LOG_WARN << "Stop condition: " << reason.str() << " at t = " << TimeManager::getCurrent()->getTime()
		<< " (" << model->getId() << ", particle id: " << model->getParticleId(index) << ", index: " << index << ")";
	LOG_WARN << "The simulation was paused and the particle was selected. The stop condition was disabled, "
		"enable it again in Debug Tools > Stop conditions.";

	if (m_stopShowInfo)
		m_showParticleInfoWindow = true;
	if (m_stopFocus)
	{
		if (model->getPosition(index).allFinite())
			focusOnSelection();
		else
			LOG_WARN << "The position of the particle is invalid, the camera cannot focus on it.";
	}
}

void Simulator_GUI_imgui::createStopConditionsGUI()
{
	const float inputWidth = 90.0f * m_scales[m_currentScaleIndex];

	ImGui::Checkbox("NaN/Inf values##stop", &m_stopOnInvalid);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Pause if a particle has an invalid position, velocity or density (NaN/Inf).");

	ImGui::Checkbox("Velocity >##stop", &m_stopOnVelocity);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Pause if the velocity of a particle exceeds the given value.");
	ImGui::SameLine();
	ImGui::SetNextItemWidth(inputWidth);
	ImGui::InputFloat("m/s##stopVelocity", &m_stopMaxVelocity, 0.0f, 0.0f, "%.4g");

	ImGui::Checkbox("Density error >##stop", &m_stopOnDensityError);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Pause if the compression (rho-rho0)/rho0 of a particle exceeds the given value.");
	ImGui::SameLine();
	ImGui::SetNextItemWidth(inputWidth);
	ImGui::InputFloat("%##stopDensity", &m_stopMaxDensityError, 0.0f, 0.0f, "%.4g");

	ImGui::Checkbox("Focus camera##stop", &m_stopFocus);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Focus the camera on the particle which triggered the stop.");
	ImGui::SameLine();
	ImGui::Checkbox("Open particle info##stop", &m_stopShowInfo);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Open the particle info window when the simulation is stopped.");

	ImGui::TextDisabled("A triggered condition is disabled, so the simulation can be continued.");
}

//////////////////////////////////////////////////////////////////////////
// arrows (glyphs) for a vector field
//////////////////////////////////////////////////////////////////////////

void Simulator_GUI_imgui::forEachArrow(const std::function<void(const unsigned int, const unsigned int, const Vector3r&)> &fct)
{
	Simulation *sim = Simulation::getCurrent();
	const Vector4r clipPlaneVec = getClipPlane();
	const Vector4r *clipPlane = m_clipEnabled ? &clipPlaneVec : nullptr;
	const Real clipSlab = getClipSlab();
	const unsigned int stride = static_cast<unsigned int>(std::max(m_arrowStride, 1));

	for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
	{
		if (!getSimulatorBase()->getVisible(i))
			continue;
		FluidModel *model = sim->getFluidModel(i);

		// the vector field with the chosen name
		const FieldDescription *field = nullptr;
		for (unsigned int k = 0; k < model->numberOfFields(); k++)
		{
			if ((model->getField(k).name == m_arrowField) && (model->getField(k).type == FieldType::Vector3))
				field = &model->getField(k);
		}
		if (field == nullptr)
			continue;

		auto process = [&](const unsigned int index)
		{
			if (index >= model->numActiveParticles())
				return;
			const Vector3r &x = model->getPosition(index);
			// no arrows for hidden particles
			if (Selection::isClipped(x, clipPlane, clipSlab))
				return;
			const Vector3r v = Eigen::Map<Vector3r>((Real*)field->getFct(index));
			if (x.allFinite() && v.allFinite())
				fct(i, index, v);
		};

		if (m_arrowParticles == 0)
		{
			if (i < m_selectedParticles.size())
			{
				for (unsigned int j = 0; j < m_selectedParticles[i].size(); j++)
					process(m_selectedParticles[i][j]);
			}
		}
		else
		{
			for (unsigned int j = 0; j < model->numActiveParticles(); j += stride)
				process(j);
		}
	}
}

void Simulator_GUI_imgui::autoScaleArrows()
{
	// the longest arrow gets the length of a few particle diameters
	Real maxNorm = 0;
	forEachArrow([&maxNorm](const unsigned int, const unsigned int, const Vector3r &v)
	{
		const Real n = v.norm();
		if (n > maxNorm)
			maxNorm = n;
	});
	const Real diameter = static_cast<Real>(2.0) * Simulation::getCurrent()->getParticleRadius();
	m_arrowScale = (maxNorm > 0) ? static_cast<float>(static_cast<Real>(5.0) * diameter / maxNorm) : 0.0f;
}

void Simulator_GUI_imgui::renderArrows()
{
	if (!m_showArrows)
		return;
	if (m_arrowScale <= 0.0f)
		autoScaleArrows();

	Simulation *sim = Simulation::getCurrent();
	const Real diameter = static_cast<Real>(2.0) * sim->getParticleRadius();
	const Real scale = static_cast<Real>(m_arrowScale);

	// camera position (for the orientation of the arrow heads)
	const Matrix4r mvInv = MiniGL::getModelviewMatrix().inverse();
	const Vector3r cameraPos = mvInv.block<3, 1>(0, 3) / mvInv(3, 3);

	// shaft and two lines for the head, which lie in the plane facing the camera
	std::vector<Vector3r> lines;
	forEachArrow([&](const unsigned int fluid, const unsigned int index, const Vector3r &v)
	{
		const Real norm = v.norm();
		if (norm <= std::numeric_limits<Real>::min())
			return;
		const Vector3r dir = v / norm;
		const Real length = m_arrowNormalize ? static_cast<Real>(3.0) * diameter : scale * norm;
		if (length <= 0)
			return;
		const Vector3r &x = sim->getFluidModel(fluid)->getPosition(index);
		const Vector3r tip = x + length * dir;

		// head: perpendicular to the arrow and to the viewing direction
		Vector3r side = dir.cross(x - cameraPos);
		if (side.squaredNorm() <= std::numeric_limits<Real>::min())
			side = dir.unitOrthogonal();
		else
			side.normalize();
		const Real headLength = static_cast<Real>(0.25) * length;
		const Vector3r headBase = tip - headLength * dir;
		const Vector3r headSide = static_cast<Real>(0.5) * headLength * side;

		lines.push_back(x);
		lines.push_back(tip);
		lines.push_back(tip);
		lines.push_back(headBase + headSide);
		lines.push_back(tip);
		lines.push_back(headBase - headSide);
	});

	float color[4] = { 0.95f, 0.95f, 0.95f, 1.0f };
	MiniGL::drawLines(lines, color);
}

void Simulator_GUI_imgui::createArrowsGUI()
{
	Simulation *sim = Simulation::getCurrent();
	ImGui::Checkbox("Show arrows", &m_showArrows);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Draw arrows for a vector field (e.g. velocity).");

	ImGui::BeginDisabled(!m_showArrows);

	// vector fields of the current fluid model
	if ((sim->numberOfFluidModels() > 0) && ImGui::BeginCombo("Field##arrows", m_arrowField.c_str()))
	{
		const unsigned int fluid = std::min(m_currentFluidModel, sim->numberOfFluidModels() - 1);
		FluidModel *model = sim->getFluidModel(fluid);
		for (unsigned int k = 0; k < model->numberOfFields(); k++)
		{
			const FieldDescription &field = model->getField(k);
			if (field.type != FieldType::Vector3)
				continue;
			const bool selected = (field.name == m_arrowField);
			if (ImGui::Selectable(field.name.c_str(), selected) && !selected)
			{
				m_arrowField = field.name;
				m_arrowScale = 0.0f;		// other field -> other magnitudes
			}
		}
		ImGui::EndCombo();
	}

	const char *particleModes[] = { "Selected particles", "All particles" };
	ImGui::Combo("Particles##arrows", &m_arrowParticles, particleModes, 2);
	if (m_arrowParticles == 1)
	{
		ImGui::SliderInt("Every n-th##arrows", &m_arrowStride, 1, 1000, "%d", ImGuiSliderFlags_Logarithmic);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Only draw an arrow for every n-th particle (performance and clarity).");
	}

	ImGui::Checkbox("Same length##arrows", &m_arrowNormalize);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("All arrows have the same length (only the direction is shown).");

	ImGui::BeginDisabled(m_arrowNormalize);
	ImGui::SliderFloat("Scale##arrows", &m_arrowScale, 1.0e-5f, 100.0f, "%.4g", ImGuiSliderFlags_Logarithmic);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Arrow length = scale * |v|");
	ImGui::SameLine();
	if (ImGui::Button("Auto##arrows"))
		autoScaleArrows();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Scale such that the longest arrow has the length of 5 particle diameters.");
	ImGui::EndDisabled();

	ImGui::EndDisabled();
}

//////////////////////////////////////////////////////////////////////////
// trajectories of the selected particles
//////////////////////////////////////////////////////////////////////////

void Simulator_GUI_imgui::syncTrajectories()
{
	// one trajectory per selected particle (first m_maxTrajectories particles):
	// keep the existing trajectories of particles which are still selected, add new ones
	Simulation *sim = Simulation::getCurrent();
	std::vector<Trajectory> trajectories;
	for (unsigned int i = 0; (i < m_selectedParticleIDs.size()) && (i < sim->numberOfFluidModels()); i++)
	{
		for (unsigned int j = 0; (j < m_selectedParticleIDs[i].size()) && (trajectories.size() < m_maxTrajectories); j++)
		{
			const unsigned int id = m_selectedParticleIDs[i][j];
			auto it = std::find_if(m_trajectories.begin(), m_trajectories.end(),
				[i, id](const Trajectory &t) { return (t.fluidModelIndex == i) && (t.id == id); });
			if (it != m_trajectories.end())
				trajectories.push_back(std::move(*it));
			else
				trajectories.push_back({ i, id, {} });
		}
	}
	m_trajectories = std::move(trajectories);
}

void Simulator_GUI_imgui::recordTrajectories()
{
	if (!m_showTrajectories)
		return;
	syncTrajectories();

	// a new point is only added if the particle moved a bit, which reduces the
	// number of points for slow particles (the current position is added when rendering)
	Simulation *sim = Simulation::getCurrent();
	const Real minDist = static_cast<Real>(0.1) * sim->getParticleRadius();
	const Real minDist2 = minDist * minDist;
	const size_t maxPoints = static_cast<size_t>(std::max(m_trajectoryMaxPoints, 2));
	for (Trajectory &t : m_trajectories)
	{
		FluidModel *model = sim->getFluidModel(t.fluidModelIndex);
		if (t.id >= model->numParticles())
			continue;
		const unsigned int index = model->getParticleIndex(t.id);
		if (index >= model->numActiveParticles())
			continue;
		const Vector3r &x = model->getPosition(index);
		if (!x.allFinite())
			continue;
		if (t.points.empty() || ((x - t.points.back()).squaredNorm() > minDist2))
			t.points.push_back(x);
		if (t.points.size() > maxPoints)
			t.points.erase(t.points.begin(), t.points.begin() + (t.points.size() - maxPoints));
	}
}

void Simulator_GUI_imgui::renderTrajectories()
{
	if (!m_showTrajectories)
		return;
	syncTrajectories();		// the selection can change while the simulation is paused

	Simulation *sim = Simulation::getCurrent();
	for (size_t k = 0; k < m_trajectories.size(); k++)
	{
		Trajectory &t = m_trajectories[k];
		if (t.points.empty())
			continue;

		// draw the recorded points + current position of the particle
		// (temporarily appended to avoid copying the points)
		bool appended = false;
		FluidModel *model = sim->getFluidModel(t.fluidModelIndex);
		if (t.id < model->numParticles())
		{
			const unsigned int index = model->getParticleIndex(t.id);
			if ((index < model->numActiveParticles()) && model->getPosition(index).allFinite())
			{
				t.points.push_back(model->getPosition(index));
				appended = true;
			}
		}

		// different colors for the trajectories (golden ratio for well distributed hues)
		float color[4] = { 1.0f, 1.0f, 0.0f, 1.0f };
		MiniGL::hsvToRgb(static_cast<float>(fmod(0.15 + 0.618034 * static_cast<double>(k), 1.0)), 0.8f, 1.0f, color);
		MiniGL::drawPolyline(t.points, color);

		if (appended)
			t.points.pop_back();
	}
}

void Simulator_GUI_imgui::createTrajectoriesGUI()
{
	if (ImGui::Checkbox("Show trajectories", &m_showTrajectories))
		m_trajectories.clear();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Record and draw the trajectories of the selected particles during the simulation\n"
			"(only the first %u selected particles).", m_maxTrajectories);

	ImGui::BeginDisabled(!m_showTrajectories);
	ImGui::SliderInt("Max. points##trajectories", &m_trajectoryMaxPoints, 100, 20000, "%d", ImGuiSliderFlags_Logarithmic);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Maximal number of points per trajectory, older points are removed.");
	if (ImGui::Button("Clear##trajectories"))
	{
		for (Trajectory &t : m_trajectories)
			t.points.clear();
	}
	if (m_showTrajectories)
	{
		size_t numPoints = 0;
		for (const Trajectory &t : m_trajectories)
			numPoints += t.points.size();
		ImGui::TextDisabled("%zu trajectories, %zu points", m_trajectories.size(), numPoints);
	}
	ImGui::EndDisabled();
}

//////////////////////////////////////////////////////////////////////////
// neighbors of the selected particles
//////////////////////////////////////////////////////////////////////////

void Simulator_GUI_imgui::clearNeighbors()
{
	m_neighborInfo.clear();
	m_fluidNeighbors.clear();
	m_boundaryNeighbors.clear();
	m_neighborSelection.clear();
	m_neighborTime = -1;
}

void Simulator_GUI_imgui::updateNeighbors()
{
	// the neighbors are determined from the current positions, so they are
	// also valid before the first step and for emitted particles.
	// Only update if the time or the selection changed.
	const Real time = TimeManager::getCurrent()->getTime();
	if ((time == m_neighborTime) && (m_selectedParticles == m_neighborSelection))
		return;
	clearNeighbors();
	m_neighborTime = time;
	m_neighborSelection = m_selectedParticles;

	Simulation *sim = Simulation::getCurrent();
	const unsigned int nFluids = sim->numberOfFluidModels();
	const Real supportRadius = sim->getSupportRadius();
	const Real supportRadius2 = supportRadius * supportRadius;

	// positions of the (first m_maxNeighborParticles) selected particles
	struct Query { unsigned int fluid; unsigned int selectionIndex; unsigned int index; Vector3r x; };
	std::vector<Query> queries;
	m_neighborInfo.resize(nFluids);
	for (unsigned int i = 0; (i < m_selectedParticles.size()) && (i < nFluids); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		m_neighborInfo[i].resize(m_selectedParticles[i].size());
		for (unsigned int j = 0; j < m_selectedParticles[i].size(); j++)
		{
			const unsigned int index = m_selectedParticles[i][j];
			if ((queries.size() < m_maxNeighborParticles) && (index < model->numActiveParticles()) &&
				model->getPosition(index).allFinite())
			{
				queries.push_back({ i, j, index, model->getPosition(index) });
				m_neighborInfo[i][j].valid = true;
				m_neighborInfo[i][j].minDistance = std::numeric_limits<Real>::max();
			}
		}
	}
	if (queries.empty())
		return;

	// bounding box of the queries extended by the support radius for a fast rejection test
	AlignedBox3r box;
	box.setEmpty();
	for (size_t q = 0; q < queries.size(); q++)
		box.extend(queries[q].x);
	box.min() -= Vector3r::Constant(supportRadius);
	box.max() += Vector3r::Constant(supportRadius);

	// test all particles (brute force, the number of queries is small)
	auto testParticle = [&](const Vector3r &xj, const bool isFluid, const unsigned int fluidIndex,
		const unsigned int index, std::vector<unsigned int> &neighbors)
	{
		if (!box.contains(xj))
			return;
		bool isNeighbor = false;
		for (size_t q = 0; q < queries.size(); q++)
		{
			const Query &query = queries[q];
			// the particle itself is not a neighbor
			if (isFluid && (query.fluid == fluidIndex) && (query.index == index))
				continue;
			const Real dist2 = (xj - query.x).squaredNorm();
			if (dist2 < supportRadius2)
			{
				NeighborInfo &info = m_neighborInfo[query.fluid][query.selectionIndex];
				if (isFluid)
					info.numFluidNeighbors++;
				else
					info.numBoundaryNeighbors++;
				const Real dist = sqrt(dist2);
				if (dist < info.minDistance)
					info.minDistance = dist;
				isNeighbor = true;
			}
		}
		if (isNeighbor)
			neighbors.push_back(index);
	};

	m_fluidNeighbors.resize(nFluids);
	for (unsigned int i = 0; i < nFluids; i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; j < model->numActiveParticles(); j++)
			testParticle(model->getPosition(j), true, i, j, m_fluidNeighbors[i]);
	}

	// boundary particles only exist for the method of Akinci et al.
	if (sim->getBoundaryHandlingMethod() == BoundaryHandlingMethods::Akinci2012)
	{
		m_boundaryNeighbors.resize(sim->numberOfBoundaryModels());
		for (unsigned int b = 0; b < sim->numberOfBoundaryModels(); b++)
		{
			BoundaryModel_Akinci2012 *bm = static_cast<BoundaryModel_Akinci2012*>(sim->getBoundaryModel(b));
			for (unsigned int j = 0; j < bm->numberOfParticles(); j++)
				testParticle(bm->getPosition(j), false, 0, j, m_boundaryNeighbors[b]);
		}
	}

	// particles without neighbors
	for (size_t q = 0; q < queries.size(); q++)
	{
		NeighborInfo &info = m_neighborInfo[queries[q].fluid][queries[q].selectionIndex];
		if (info.numFluidNeighbors + info.numBoundaryNeighbors == 0)
			info.minDistance = 0;
	}
}

const Simulator_GUI_imgui::NeighborInfo* Simulator_GUI_imgui::getNeighborInfo(const unsigned int fluidModelIndex, const unsigned int selectionIndex) const
{
	if (!m_showNeighbors || (fluidModelIndex >= m_neighborInfo.size()) || (selectionIndex >= m_neighborInfo[fluidModelIndex].size()))
		return nullptr;
	// only the first selected particles have neighbor information
	const NeighborInfo &info = m_neighborInfo[fluidModelIndex][selectionIndex];
	return info.valid ? &info : nullptr;
}

void Simulator_GUI_imgui::renderNeighbors()
{
	if (!m_showNeighbors)
		return;
	updateNeighbors();

	Simulation *sim = Simulation::getCurrent();
	float fluidColor[4] = { 1.0f, 0.75f, 0.0f, 1.0f };		// orange
	float boundaryColor[4] = { 0.1f, 0.8f, 0.2f, 1.0f };	// green
	// slightly larger than the normal particles, so that the highlighted particles are visible
	const Real scale = static_cast<Real>(1.03);
	for (unsigned int i = 0; (i < m_fluidNeighbors.size()) && (i < sim->numberOfFluidModels()); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		if (getSimulatorBase()->getVisible(i) && (model->numActiveParticles() > 0))
			Simulator_OpenGL::renderParticleSubset(&model->getPosition(0), model->numActiveParticles(), m_fluidNeighbors[i], fluidColor, scale);
	}
	if (sim->getBoundaryHandlingMethod() == BoundaryHandlingMethods::Akinci2012)
	{
		for (unsigned int b = 0; (b < m_boundaryNeighbors.size()) && (b < sim->numberOfBoundaryModels()); b++)
		{
			BoundaryModel_Akinci2012 *bm = static_cast<BoundaryModel_Akinci2012*>(sim->getBoundaryModel(b));
			if (bm->numberOfParticles() > 0)
				Simulator_OpenGL::renderParticleSubset(&bm->getPosition(0), bm->numberOfParticles(), m_boundaryNeighbors[b], boundaryColor, scale);
		}
	}
}

void Simulator_GUI_imgui::createNeighborsGUI()
{
	if (ImGui::Checkbox("Show neighbors", &m_showNeighbors))
		clearNeighbors();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Highlight all particles within the support radius of the selected particles\n"
			"(fluid: orange, boundary particles: green) and show the number of neighbors\n"
			"and the distance to the nearest neighbor in the particle info window.\n"
			"Only the first %u selected particles are considered.", m_maxNeighborParticles);

	if (m_showNeighbors)
	{
		size_t numFluid = 0, numBoundary = 0;
		for (size_t i = 0; i < m_fluidNeighbors.size(); i++)
			numFluid += m_fluidNeighbors[i].size();
		for (size_t i = 0; i < m_boundaryNeighbors.size(); i++)
			numBoundary += m_boundaryNeighbors[i].size();
		ImGui::TextDisabled("Neighbors: %zu fluid, %zu boundary particles", numFluid, numBoundary);
	}
}

void Simulator_GUI_imgui::initSimulationParameterGUI()
{
	imguiParameters::cleanup();

	Simulation *sim = Simulation::getCurrent();

	imguiParameters::createParameterObjectGUI(sim);
	imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) sim->getTimeStep());

	// Enum for all fluid models
	if (sim->numberOfFluidModels() > 0)
	{
		FluidModel* model = sim->getFluidModel(m_currentFluidModel);

		// Select fluid model
		{
			imguiParameters::imguiEnumParameter* param = new imguiParameters::imguiEnumParameter();
			param->description = "Select a fluid model to set its parameters below.";
			param->label = "Current fluid model";
			param->readOnly = false;
			for (unsigned int j = 0; j < sim->numberOfFluidModels(); j++)
			{
				param->items.push_back(sim->getFluidModel(j)->getId());
			}
			param->getFct = [this]() -> int { return m_currentFluidModel; };
			param->setFct = [this](int v) { m_currentFluidModel = v; initSimulationParameterGUI(); };
			imguiParameters::addParam("Fluid Model", "", param);
		}

		// show GUI only for currently selected fluid model
		unsigned int i = m_currentFluidModel;

		m_colorFieldNames.clear();
		m_colorFieldNames.resize(model->numberOfFields());

		// Select color field
		{
			imguiParameters::imguiEnumParameter* param = new imguiParameters::imguiEnumParameter();
			param->description = "Choose vector or scalar field for particle coloring.";
			param->label = "Color field";
			param->readOnly = false;
			int idx = 0;
			for (unsigned int j = 0; j < model->numberOfFields(); j++)
			{
				const FieldDescription& field = model->getField(j);
				if ((field.type == FieldType::Scalar) || (field.type == FieldType::Vector3) || 
					(field.type == FieldType::UInt) || (field.type == FieldType::Matrix3) ||
					(field.type == FieldType::Vector6) || (field.type == FieldType::Matrix6))
				{
					std::string fieldName = field.name;
					m_colorFieldNames[idx] = fieldName;
					if (field.methodName != "") 
						fieldName = fieldName + " (" + field.methodName + ")";

					param->items.push_back(fieldName);
					idx++;
				}
			}
			param->getFct = [this]() -> int { 
				const std::string& fieldName = getSimulatorBase()->getColorField(m_currentFluidModel);
				for (auto i = 0; i < m_colorFieldNames.size(); i++)
				{
					if (m_colorFieldNames[i] == fieldName)
						return i;
				}
				return 0;
			};
			param->setFct = [this](int v) { 
				getSimulatorBase()->setColorField(m_currentFluidModel, m_colorFieldNames[v]); 
				getSimulatorBase()->determineMinMaxOfScalarField();
				getSimulatorBase()->updateScalarField();
			};
			imguiParameters::addParam("Fluid Model", model->getId(), param);
		}

		// Select color map type
		{
			imguiParameters::imguiEnumParameter* param = new imguiParameters::imguiEnumParameter();
			param->description = "Choose a color map.";
			param->label = "Color map";
			param->readOnly = false;
			param->items.push_back("None");
			param->items.push_back("Jet");
			param->items.push_back("Plasma");
			param->items.push_back("CoolWarm");
			param->items.push_back("BlueWhiteRed");
			param->items.push_back("Seismic");
			param->getFct = [this]() -> int { return getSimulatorBase()->getColorMapType(m_currentFluidModel); };
			param->setFct = [this](int v) { getSimulatorBase()->setColorMapType(m_currentFluidModel, v); };
			imguiParameters::addParam("Fluid Model", model->getId(), param);
		}

		// Select color min/max value
		{
			imguiParameters::imguiNumericParameter<Real>* param1 = new imguiParameters::imguiNumericParameter<Real>();
			param1->description = "Minimal value used for color-coding the color field in the rendering process.";
			param1->label = "Min. value (shader)";
			param1->getFct = [this]() -> Real { return getSimulatorBase()->getRenderMinValue(m_currentFluidModel); };
			param1->setFct = [this](Real v) { getSimulatorBase()->setRenderMinValue(m_currentFluidModel, v); };
			imguiParameters::addParam("Fluid Model", model->getId(), param1);

			imguiParameters::imguiNumericParameter<Real>* param2 = new imguiParameters::imguiNumericParameter<Real>();
			param2->description = "Maximal value used for color-coding the color field in the rendering process.";
			param2->label = "Max. value (shader)";
			param2->getFct = [this]() -> Real { return getSimulatorBase()->getRenderMaxValue(m_currentFluidModel); };
			param2->setFct = [this](Real v) { getSimulatorBase()->setRenderMaxValue(m_currentFluidModel, v); };
			imguiParameters::addParam("Fluid Model", model->getId(), param2);

			// buttons in one row: rescale, select particle with max./min. value
			imguiParameters::imguiCustomParameter* param3 = new imguiParameters::imguiCustomParameter();
			param3->label = "Rescale";
			param3->drawFct = [this]() {
				if (ImGui::Button("Rescale"))
					getSimulatorBase()->determineMinMaxOfScalarField();
				if (ImGui::IsItemHovered())
					ImGui::SetTooltip("Recompute min and max values for color-coding the color field in the rendering process.");
				ImGui::SameLine();
				if (ImGui::Button("Select max."))
					selectParticleWithExtremeValue(m_currentFluidModel, true);
				if (ImGui::IsItemHovered())
					ImGui::SetTooltip("Select the particle with the maximum value of the color field (key F: focus on it).");
				ImGui::SameLine();
				if (ImGui::Button("Select min."))
					selectParticleWithExtremeValue(m_currentFluidModel, false);
				if (ImGui::IsItemHovered())
					ImGui::SetTooltip("Select the particle with the minimum value of the color field (key F: focus on it).");
			};
			imguiParameters::addParam("Fluid Model", model->getId(), param3);

			imguiParameters::imguiBoolParameter* param4 = new imguiParameters::imguiBoolParameter();
			param4->description = "Define if fluid phase is rendered.";
			param4->label = "Visible";
			param4->getFct = [this]() -> bool { return getSimulatorBase()->getVisible(m_currentFluidModel); };
			param4->setFct = [this](bool v) { getSimulatorBase()->setVisible(m_currentFluidModel, v); };
			imguiParameters::addParam("Fluid Model", model->getId(), param4);
		}

		imguiParameters::createParameterObjectGUI(model);
		imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) model->getXSPH());
		imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) model->getDragBase());
		imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) model->getSurfaceTensionBase());
		imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) model->getViscosityBase());
		imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) model->getVorticityBase());
		imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*) model->getElasticityBase());
	}
	
	initImguiParameters();

	if (m_simulatorBase)
	{
		imguiParameters::createParameterObjectGUI(m_simulatorBase);
#ifdef USE_EMBEDDED_PYTHON
		if (m_simulatorBase->getScriptObject())
			imguiParameters::createParameterObjectGUI(m_simulatorBase->getScriptObject());
#endif
	}

#ifdef USE_DEBUG_TOOLS
	imguiParameters::createParameterObjectGUI((GenParam::ParameterObject*)sim->getDebugTools());
#endif
}

void Simulator_GUI_imgui::initParameterGUI()
{
}

void Simulator_GUI_imgui::update()
{
	// Start the Dear ImGui frame
	ImGui_ImplOpenGL3_NewFrame();
	ImGui_ImplGlfw_NewFrame();
	ImGui::NewFrame();

	// init dock space
	static ImGuiDockNodeFlags dockspaceFlags = ImGuiDockNodeFlags_PassthruCentralNode | ImGuiDockNodeFlags_NoDockingInCentralNode | ImGuiDockNodeFlags_AutoHideTabBar;
	ImGuiWindowFlags windowFlags = ImGuiWindowFlags_MenuBar | ImGuiWindowFlags_NoDocking;
	ImGuiViewport* viewport = ImGui::GetMainViewport();

	// add enough space for the menubar
	ImVec2 pos = viewport->Pos;
	ImVec2 size = viewport->Size;
	size.y -= m_baseSize * m_scales[m_currentScaleIndex];
	pos.y += m_baseSize * m_scales[m_currentScaleIndex];

	ImGui::SetNextWindowPos(pos);
	ImGui::SetNextWindowSize(size);
	ImGui::SetNextWindowViewport(viewport->ID);
	windowFlags |= ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove;
	windowFlags |= ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoNavFocus;
	if (dockspaceFlags & ImGuiDockNodeFlags_PassthruCentralNode) 
		windowFlags |= ImGuiWindowFlags_NoBackground;

	ImGui::PushFont(m_fonts[m_currentScaleIndex]);
	ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
	ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
	ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
	ImGui::Begin("DockSpace", nullptr, windowFlags);

	ImGuiID dockspaceID = ImGui::GetID("DockSpace");
	m_dockSpaceId = dockspaceID;		// used to find the free area of the 3D view (color bar)
	ImGui::DockSpace(dockspaceID, ImVec2(0.0f, 0.0f), dockspaceFlags);
	static int first = true;
	if (!m_iniFound && first)
	{
		first = false;
		ImGui::DockBuilderRemoveNode(dockspaceID);
		ImGui::DockBuilderAddNode(dockspaceID, dockspaceFlags | ImGuiDockNodeFlags_DockSpace);
		ImGui::DockBuilderSetNodeSize(dockspaceID, viewport->Size);

		ImGuiID dock_id_top = -1;
		auto dock_id_bottom = ImGui::DockBuilderSplitNode(dockspaceID, ImGuiDir_Down, 0.3f, nullptr, &dock_id_top);
		ImGuiID dock_id_right = -1;
		auto dock_id_left = ImGui::DockBuilderSplitNode(dock_id_top, ImGuiDir_Left, 0.3f, nullptr, &dock_id_right);
		ImGui::DockBuilderDockWindow("Settings", dock_id_left);
		ImGui::DockBuilderDockWindow("Log", dock_id_bottom);

		ImGui::DockBuilderFinish(dockspaceID);
	}

	ImGui::End();
	ImGui::PopStyleVar(3);

	createMenuBar();
	
	createSimulationParameterGUI();
	ImGui::PopFont();

	// Rendering
	ImGui::Render();
	ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

void Simulator_GUI_imgui::destroy()
{
	// Cleanup
	ImGui_ImplOpenGL3_Shutdown();
	ImGui_ImplGlfw_Shutdown();
	ImPlot::DestroyContext();
	ImGui::DestroyContext();
	Simulator_OpenGL::destroyShaders();
}

void Simulator_GUI_imgui::cleanup()
{
	// the callback uses this GUI object -> remove it while the simulator base still exists
	m_simulatorBase->removeTimeStepCB(m_timeStepCBId);
	MiniGL::getKeyFunc().clear();
}

void Simulator_GUI_imgui::render()
{
	float gridColor[4] = { 0.2f, 0.2f, 0.2f, 1.0f };
	const bool sim2D = Simulation::getCurrent()->is2DSimulation();
	if (sim2D)
		MiniGL::drawGrid_xy(gridColor);
	else
		MiniGL::drawGrid_xz(gridColor);

	MiniGL::coordinateSystem();

	// camera follows the selected particles: move the rotation center (and with it the camera)
	if (m_followSelection)
	{
		Vector3r center;
		Real radius;
		if (getSelectionCenter(center, radius))
			MiniGL::setRotationCenter(center, false);
	}

	// clipping plane for all particle shaders (zero vector = no clipping)
	Simulator_OpenGL::setClipPlane(getClipPlane().cast<float>());
	Simulator_OpenGL::setClipSlab(static_cast<float>(getClipSlab()));

	Simulation *sim = Simulation::getCurrent();
	for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
	{
		float fluidColor[4] = { 0.3f, 0.5f, 0.9f, 1.0f };
		MiniGL::hsvToRgb(0.61f - 0.1f*i, 0.66f, 0.9f, fluidColor);
		FluidModel *model = sim->getFluidModel(i);
		SimulatorBase *base = getSimulatorBase();

		if (!base->getVisible(i))
			continue;

		const FieldDescription* field = nullptr;
		field = &model->getField(base->getColorField(i));

		bool useScalarField = true;
		if ((field == nullptr) || (base->getScalarField(i).size() == 0))
			useScalarField = false;
		Simulator_OpenGL::renderFluid(model, fluidColor, base->getColorMapType(i),
			useScalarField, base->getScalarField(i), base->getRenderMinValue(i), base->getRenderMaxValue(i));
		Simulator_OpenGL::renderSelectedParticles(model, getSelectedParticles(), base->getColorMapType(i),
			base->getRenderMinValue(i), base->getRenderMaxValue(i));
	}
	renderNeighbors();
	renderTrajectories();
	renderArrows();
	renderBoundary();
	renderClipPlaneOutline();
	update();
}

Vector4r Simulator_GUI_imgui::getClipPlane() const
{
	// plane (n, d): particles x with n.dot(x) + d < 0 are clipped
	if (!m_clipEnabled)
		return Vector4r::Zero();
	const Real sign = m_clipFlip ? static_cast<Real>(-1.0) : static_cast<Real>(1.0);
	Vector4r plane = Vector4r::Zero();
	plane[m_clipAxis] = sign;
	plane[3] = -sign * static_cast<Real>(m_clipPosition);
	return plane;
}

Real Simulator_GUI_imgui::getClipSlab() const
{
	// slab mode: only particles with 0 <= n.dot(x) + d <= thickness are visible
	if (!m_clipEnabled || !m_clipSlab || (m_clipSlabThickness <= 0.0f))
		return 0;
	return static_cast<Real>(m_clipSlabThickness);
}

void Simulator_GUI_imgui::fitClipPlaneToScene(const bool centerPlane)
{
	// determine the bounding box of all fluid particles and boundary geometry
	Simulation *sim = Simulation::getCurrent();
	AlignedBox3r box;
	box.setEmpty();
	for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; j < model->numActiveParticles(); j++)
			box.extend(model->getPosition(j));
	}
	for (unsigned int i = 0; i < sim->numberOfBoundaryModels(); i++)
	{
		BoundaryModel *bm = sim->getBoundaryModel(i);
		if (bm->getRigidBodyObject() != nullptr)
		{
			const std::vector<Vector3r> &vertices = bm->getRigidBodyObject()->getVertices();
			for (size_t j = 0; j < vertices.size(); j++)
				box.extend(vertices[j]);
		}
	}
	if (box.isEmpty())
	{
		box.extend(Vector3r(-1.0, -1.0, -1.0));
		box.extend(Vector3r(1.0, 1.0, 1.0));
	}

	// add a small margin so that the plane can be moved slightly beyond the scene
	const Vector3r margin = Vector3r::Constant(static_cast<Real>(2.0) * sim->getParticleRadius());
	m_clipBoxMin = box.min() - margin;
	m_clipBoxMax = box.max() + margin;
	m_clipBoxValid = true;

	const float minPos = static_cast<float>(m_clipBoxMin[m_clipAxis]);
	const float maxPos = static_cast<float>(m_clipBoxMax[m_clipAxis]);
	if (centerPlane)
		m_clipPosition = 0.5f * (minPos + maxPos);
	else
		m_clipPosition = std::min(std::max(m_clipPosition, minPos), maxPos);
}

void Simulator_GUI_imgui::createClipPlaneGUI()
{
	if (ImGui::Checkbox("Enable##clipPlane", &m_clipEnabled))
	{
		if (m_clipEnabled && !m_clipBoxValid)
			fitClipPlaneToScene(true);
	}
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Only render particles on one side of an axis-aligned plane.");

	ImGui::SameLine();
	if (ImGui::Button("Move to selection##clipPlane"))
		moveClipPlaneToSelection();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Move the plane to the selected particles so that they lie on the cut surface.\n"
			"The side facing the camera is hidden, so the selected particles are visible.");

	ImGui::BeginDisabled(!m_clipEnabled);

	// plane normal
	const bool sim2D = Simulation::getCurrent()->is2DSimulation();
	const char* axisNames[] = { "X", "Y", "Z" };
	const int numAxes = sim2D ? 2 : 3;
	ImGui::Text("Normal");
	for (int a = 0; a < numAxes; a++)
	{
		ImGui::SameLine();
		if (ImGui::RadioButton(axisNames[a], &m_clipAxis, a))
			fitClipPlaneToScene(true);
	}

	// position of the plane along the selected axis
	if (!m_clipBoxValid)
		fitClipPlaneToScene(true);
	ImGui::SliderFloat("Position##clipPlane", &m_clipPosition,
		static_cast<float>(m_clipBoxMin[m_clipAxis]), static_cast<float>(m_clipBoxMax[m_clipAxis]), "%.3f");
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Drag to move the plane. Ctrl+click to enter a value.");

	ImGui::Checkbox("Flip side##clipPlane", &m_clipFlip);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Unchecked: show particles above the plane, checked: below the plane.");
	ImGui::SameLine();
	ImGui::Checkbox("Show plane##clipPlane", &m_clipShowOutline);

	// slab: only a layer of the given thickness above the plane is visible
	if (ImGui::Checkbox("Slab##clipPlane", &m_clipSlab))
	{
		// initial thickness: a few particle layers
		if (m_clipSlab && (m_clipSlabThickness <= 0.0f))
			m_clipSlabThickness = static_cast<float>(8.0 * Simulation::getCurrent()->getParticleRadius());
	}
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Only show a slab (layer) of the given thickness above the plane,\n"
			"e.g. to look at a thin slice through the fluid.");
	ImGui::BeginDisabled(!m_clipSlab);
	const float diameter = static_cast<float>(2.0 * Simulation::getCurrent()->getParticleRadius());
	const float maxThickness = std::max(static_cast<float>(m_clipBoxMax[m_clipAxis] - m_clipBoxMin[m_clipAxis]), 2.0f * diameter);
	ImGui::SliderFloat("Thickness##clipPlane", &m_clipSlabThickness, 0.5f * diameter, maxThickness, "%.4f", ImGuiSliderFlags_Logarithmic);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Thickness of the slab (%.2f particle diameters).", m_clipSlabThickness / diameter);
	ImGui::EndDisabled();

	if (ImGui::Button("Fit to scene##clipPlane"))
		fitClipPlaneToScene(false);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Recompute the slider range from the current scene extent.");

	ImGui::EndDisabled();
}

void Simulator_GUI_imgui::selectParticleWithExtremeValue(const unsigned int fluidModelIndex, const bool selectMax)
{
	Simulation *sim = Simulation::getCurrent();
	if (fluidModelIndex >= sim->numberOfFluidModels())
		return;
	FluidModel *model = sim->getFluidModel(fluidModelIndex);
	const unsigned int nParticles = model->numActiveParticles();
	if (nParticles == 0)
		return;

	// use the same values as for the color-coding (e.g. norm of a vector field)
	getSimulatorBase()->updateScalarField();
	const std::vector<float> &values = getSimulatorBase()->getScalarField(fluidModelIndex);
	if (values.size() < nParticles)
		return;

	unsigned int best = 0;
	for (unsigned int i = 1; i < nParticles; i++)
	{
		if (selectMax ? (values[i] > values[best]) : (values[i] < values[best]))
			best = i;
	}

	selectSingleParticle(fluidModelIndex, best);

	LOG_INFO << (selectMax ? "Max. " : "Min. ") << getSimulatorBase()->getColorField(fluidModelIndex)
		<< ": " << values[best] << " (particle index: " << best << ", id: " << model->getParticleId(best) << ")";
}

void Simulator_GUI_imgui::selectSingleParticle(const unsigned int fluidModelIndex, const unsigned int index)
{
	Simulation *sim = Simulation::getCurrent();
	if (fluidModelIndex >= sim->numberOfFluidModels())
		return;
	FluidModel *model = sim->getFluidModel(fluidModelIndex);
	if (index >= model->numActiveParticles())
		return;

	// replace the current selection by this particle
	// (store the ID as well since the particle index changes when sorting)
	m_selectedParticles.clear();
	m_selectedParticleIDs.clear();
	m_selectedParticles.resize(sim->numberOfFluidModels());
	m_selectedParticleIDs.resize(sim->numberOfFluidModels());
	m_selectedParticles[fluidModelIndex].push_back(index);
	m_selectedParticleIDs[fluidModelIndex].push_back(model->getParticleId(index));

	// allow to drag the selected particle with the middle mouse button (as for a mouse selection)
	MiniGL::setMouseMoveFunc(2, mouseMove);
}

void Simulator_GUI_imgui::moveClipPlaneToSelection()
{
	Simulation *sim = Simulation::getCurrent();
	const int a = m_clipAxis;

	// extent of the selected particles along the plane normal
	Real minCoord = std::numeric_limits<Real>::max();
	Real maxCoord = -std::numeric_limits<Real>::max();
	bool found = false;
	for (unsigned int i = 0; (i < m_selectedParticles.size()) && (i < sim->numberOfFluidModels()); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; j < m_selectedParticles[i].size(); j++)
		{
			const unsigned int index = m_selectedParticles[i][j];
			if (index >= model->numActiveParticles())
				continue;
			const Real x = model->getPosition(index)[a];
			if (x < minCoord) minCoord = x;
			if (x > maxCoord) maxCoord = x;
			found = true;
		}
	}
	if (!found)
	{
		LOG_INFO << "Clipping plane: no particles selected.";
		return;
	}

	// camera position in world coordinates (eye = origin in eye coordinates)
	const Matrix4r mvInv = MiniGL::getModelviewMatrix().inverse();
	const Real cameraCoord = mvInv(a, 3) / mvInv(3, 3);

	// hide the side of the plane which faces the camera, so that the camera looks
	// at the cut surface: camera above the selection -> show the lower side (flip)
	const Real selectionCenter = static_cast<Real>(0.5) * (minCoord + maxCoord);
	m_clipFlip = (cameraCoord > selectionCenter);

	// put the plane through the outermost selected particle on the camera side,
	// so that all selected particles are visible. A tiny offset avoids that this
	// particle is clipped due to round-off errors.
	const Real eps = static_cast<Real>(1.0e-3) * sim->getParticleRadius();
	const Real position = m_clipFlip ? maxCoord + eps : minCoord - eps;

	// slab mode: the slab starts at the plane and extends away from the camera,
	// it must be thick enough to contain all selected particles
	if (m_clipSlab)
	{
		const float minThickness = static_cast<float>(maxCoord - minCoord + static_cast<Real>(4.0) * eps);
		if (m_clipSlabThickness < minThickness)
			m_clipSlabThickness = minThickness;
	}

	m_clipEnabled = true;
	fitClipPlaneToScene(false);		// update slider range for the current scene
	m_clipPosition = static_cast<float>(position);
}

bool Simulator_GUI_imgui::getSelectionCenter(Vector3r &center, Real &radius)
{
	// bounding sphere (center of the bounding box) of all selected particles
	Simulation *sim = Simulation::getCurrent();
	AlignedBox3r box;
	box.setEmpty();
	for (unsigned int i = 0; i < m_selectedParticles.size(); i++)
	{
		if (i >= sim->numberOfFluidModels())
			break;
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; j < m_selectedParticles[i].size(); j++)
		{
			const unsigned int index = m_selectedParticles[i][j];
			// ignore particles with invalid positions (NaN/Inf)
			if ((index < model->numActiveParticles()) && model->getPosition(index).allFinite())
				box.extend(model->getPosition(index));
		}
	}
	if (box.isEmpty())
		return false;
	center = box.center();
	radius = static_cast<Real>(0.5) * box.diagonal().norm();
	return true;
}

void Simulator_GUI_imgui::focusOnSelection()
{
	Vector3r center;
	Real radius;
	if (!getSelectionCenter(center, radius))
	{
		LOG_INFO << "Focus: no particles selected.";
		return;
	}

	// distance so that the selection (plus some margin) fits on the screen,
	// but at least a few particle diameters
	const Real particleRadius = Simulation::getCurrent()->getParticleRadius();
	MiniGL::focusOnSphere(center, radius + particleRadius, static_cast<Real>(30.0) * particleRadius);
}

void Simulator_GUI_imgui::resetRotationCenter()
{
	m_followSelection = false;
	MiniGL::resetRotationCenter();
}

void Simulator_GUI_imgui::createCameraGUI()
{
	if (ImGui::Button("Focus on selection"))
		focusOnSelection();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Rotate around the selected particles and move the camera to them (key: F).");

	ImGui::SameLine();
	if (ImGui::Button("Reset center"))
		resetRotationCenter();
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Rotate around the origin again (key: Shift+F).");

	if (ImGui::Checkbox("Follow selection", &m_followSelection))
	{
		// center the selection first, then the camera moves along with it
		if (m_followSelection)
			focusOnSelection();
	}
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("The camera follows the selected particles during the simulation.");

	const Vector3r &c = MiniGL::getRotationCenter();
	ImGui::TextDisabled("Rotation center: (%.3f, %.3f, %.3f)", (double)c[0], (double)c[1], (double)c[2]);
}

void Simulator_GUI_imgui::renderClipPlaneOutline()
{
	if (!m_clipEnabled || !m_clipShowOutline || !m_clipBoxValid)
		return;

	// the plane is drawn as a rectangle bounded by the scene bounding box
	const int a = m_clipAxis;
	const int b = (a + 1) % 3;
	const int c = (a + 2) % 3;
	float color[4] = { 1.0f, 0.8f, 0.0f, 1.0f };
	const float radius = static_cast<float>(0.25 * Simulation::getCurrent()->getParticleRadius());
	auto drawRectangle = [&](const Real position)
	{
		Vector3r corners[4];
		for (int k = 0; k < 4; k++)
		{
			corners[k][a] = position;
			corners[k][b] = ((k == 1) || (k == 2)) ? m_clipBoxMax[b] : m_clipBoxMin[b];
			corners[k][c] = (k >= 2) ? m_clipBoxMax[c] : m_clipBoxMin[c];
		}
		for (int k = 0; k < 4; k++)
			MiniGL::drawCylinder(corners[k], corners[(k + 1) % 4], color, radius, 8, false);
	};
	drawRectangle(static_cast<Real>(m_clipPosition));

	// slab: second plane on the visible side
	const Real slab = getClipSlab();
	if (slab > 0)
	{
		const Real sign = m_clipFlip ? static_cast<Real>(-1.0) : static_cast<Real>(1.0);
		drawRectangle(static_cast<Real>(m_clipPosition) + sign * slab);
	}
}

void Simulator_GUI_imgui::renderBoundary()
{
	Simulation *sim = Simulation::getCurrent();
	SimulatorBase *base = getSimulatorBase();
	const Utilities::SceneLoader::Scene& scene = SceneConfiguration::getCurrent()->getScene();
	const int renderWalls = base->getValue<int>(SimulatorBase::RENDER_WALLS);

	if (((renderWalls == 1) || (renderWalls == 2)) &&
		(sim->getBoundaryHandlingMethod() == BoundaryHandlingMethods::Akinci2012))
	{
		for (int body = sim->numberOfBoundaryModels() - 1; body >= 0; body--)
		{
			if ((renderWalls == 1) || (!scene.boundaryModels[body]->isWall))
			{
				BoundaryModel_Akinci2012 *bm = static_cast<BoundaryModel_Akinci2012*>(sim->getBoundaryModel(body));
				Eigen::Matrix<float, 4, 1, Eigen::DontAlign> col = scene.boundaryModels[body]->color.cast<float>();
				Simulator_OpenGL::renderBoundaryParticles(bm, col.data(), base->getRenderMinValue(0), base->getRenderMaxValue(0));
			}
		}
	}
	else if ((renderWalls == 3) || (renderWalls == 4))
	{
		for (int body = sim->numberOfBoundaryModels() - 1; body >= 0; body--)
		{
			if ((renderWalls == 3) || (!scene.boundaryModels[body]->isWall))
			{
				BoundaryModel *bm = sim->getBoundaryModel(body);
				Eigen::Matrix<float, 4, 1, Eigen::DontAlign> col = scene.boundaryModels[body]->color.cast<float>();
				Simulator_OpenGL::renderBoundary(bm, col.data());
			}
		}
	}
}

void Simulator_GUI_imgui::reset()
{
	// keep the selection: the simulation is already reset (see SimulatorBase::reset()),
	// so the indices of the selected particles are determined from their IDs.
	// Particles which do not exist after the reset (e.g. emitted particles) are removed.
	Simulation *sim = Simulation::getCurrent();
	bool selected = false;
	m_selectedParticles.resize(m_selectedParticleIDs.size());
	for (unsigned int i = 0; i < m_selectedParticleIDs.size(); i++)
	{
		std::vector<unsigned int> &ids = m_selectedParticleIDs[i];
		std::vector<unsigned int> &indices = m_selectedParticles[i];
		indices.clear();
		if (i >= sim->numberOfFluidModels())
		{
			ids.clear();
			continue;
		}
		FluidModel *model = sim->getFluidModel(i);
		std::vector<unsigned int> validIds;
		for (const unsigned int id : ids)
		{
			if (id >= model->numParticles())
				continue;
			const unsigned int index = model->getParticleIndex(id);
			if (index >= model->numActiveParticles())
				continue;		// e.g. emitted particle which is not active anymore
			validIds.push_back(id);
			indices.push_back(index);
		}
		ids = std::move(validIds);
		selected = selected || !indices.empty();
	}
	if (!selected)
	{
		m_selectedParticles.clear();
		m_selectedParticleIDs.clear();
		MiniGL::setMouseMoveFunc(-1, NULL);
	}

	clearAllPlots();
	clearStatistics();
	clearNeighbors();
	m_trajectories.clear();
}

void Simulator_GUI_imgui::selection(const Vector2i &start, const Vector2i &end, void *clientData)
{
	Simulator_GUI_imgui *gui = (Simulator_GUI_imgui*)clientData;
	Simulation *sim = Simulation::getCurrent();
	std::vector<std::vector<unsigned int>> &selectedParticles = gui->getSelectedParticles();
	std::vector<std::vector<unsigned int>>& selectedParticleIDs = gui->getSelectedParticleIDs();
	selectedParticles.resize(sim->numberOfFluidModels());
	selectedParticleIDs.resize(sim->numberOfFluidModels());
	bool selected = false;

	// particles hidden by the clipping plane cannot be selected
	const Vector4r clipPlaneVec = gui->getClipPlane();
	const Vector4r *clipPlane = gui->m_clipEnabled ? &clipPlaneVec : nullptr;
	const Real clipSlab = gui->getClipSlab();

	// single click (start == end): select the particle under the mouse pointer
	// which is nearest to the camera
	if (start == end)
	{
		int bestModel = -1;
		unsigned int bestIndex = 0;
		Real bestT = std::numeric_limits<Real>::max();
		for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
		{
			FluidModel *model = sim->getFluidModel(i);
			selectedParticles[i].clear();
			selectedParticleIDs[i].clear();
			const unsigned int nParticles = model->numActiveParticles();
			if (nParticles != 0)
			{
				unsigned int hit;
				Real t;
				if (Selection::pickParticle(start, &model->getPosition(0), &model->getPosition(nParticles - 1),
					sim->getParticleRadius(), hit, t, clipPlane, clipSlab) && (t < bestT))
				{
					bestT = t;
					bestModel = static_cast<int>(i);
					bestIndex = hit;
				}
			}
		}
		if (bestModel != -1)
		{
			selected = true;
			FluidModel *model = sim->getFluidModel(bestModel);
			selectedParticles[bestModel].push_back(bestIndex);
			selectedParticleIDs[bestModel].push_back(model->getParticleId(bestIndex));
		}
	}
	else
	{
		for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
		{
			FluidModel* model = sim->getFluidModel(i);

			// indices and IDs must always be cleared together (see updateZSort())
			selectedParticles[i].clear();
			selectedParticleIDs[i].clear();
			const unsigned int nParticles = model->numActiveParticles();
			if (nParticles != 0)
			{
				Selection::selectRect(start, end, &model->getPosition(0),
					&model->getPosition(model->numActiveParticles() - 1),
					selectedParticles[i], clipPlane, clipSlab);
				if (selectedParticles[i].size() > 0)
				{
					selected = true;

					// store the IDs of the selected particles since the index will be resorted
					for (unsigned int j = 0; j < selectedParticles[i].size(); j++)
					{
						// get ID of particle
						unsigned int id = model->getParticleId(selectedParticles[i][j]);
						selectedParticleIDs[i].push_back(id);
					}
				}
			}
		}
	}
	if (selected)
		MiniGL::setMouseMoveFunc(2, mouseMove);
	else
		MiniGL::setMouseMoveFunc(-1, NULL);

	MiniGL::unproject(end[0], end[1], gui->m_oldMousePos);
}


void Simulator_GUI_imgui::mouseMove(int x, int y, void *clientData)
{
	Simulator_GUI_imgui *gui = (Simulator_GUI_imgui*)clientData;
	Simulation *sim = Simulation::getCurrent();
	std::vector<std::vector<unsigned int>> &selectedParticles = gui->getSelectedParticles();

	Vector3r mousePos;
	MiniGL::unproject(x, y, mousePos);
	const Vector3r diff = mousePos - gui->m_oldMousePos;

	TimeManager *tm = TimeManager::getCurrent();
	const Real h = tm->getTimeStepSize();

	for (unsigned int i = 0; i < sim->numberOfFluidModels(); i++)
	{
		FluidModel *model = sim->getFluidModel(i);
		for (unsigned int j = 0; j < selectedParticles[i].size(); j++)
		{
			model->getVelocity(selectedParticles[i][j]) += 5.0*diff / h;
		}
	}
	gui->m_oldMousePos = mousePos;
}

void Simulator_GUI_imgui::particleInfo()
{
	if (m_selectedParticles.size() > 0)
		SimulatorBase::particleInfo(m_selectedParticles);
}

void Simulator_GUI_imgui::run()
{
	MiniGL::mainLoop();
}

void Simulator_GUI_imgui::stop()
{
	MiniGL::leaveMainLoop();
}

void Simulator_GUI_imgui::addKeyFunc(int key, int modifiers, std::function<void()> const& func)
{
	MiniGL::addKeyFunc(key, modifiers, func);
}

void Simulator_GUI_imgui::switchPause()
{
	m_simulatorBase->setValue(SimulatorBase::PAUSE, !m_simulatorBase->getValue<bool>(SimulatorBase::PAUSE));
}

void Simulator_GUI_imgui::switchDrawMode()
{
	if (MiniGL::getDrawMode() == GL_LINE)
		MiniGL::setDrawMode(GL_FILL);
	else
		MiniGL::setDrawMode(GL_LINE);
}

void Simulator_GUI_imgui::updateZSort()
{
	// update selected particles
	Simulation* sim = Simulation::getCurrent();	
	std::vector<std::vector<unsigned int>>& selectedParticles = getSelectedParticles();
	std::vector<std::vector<unsigned int>>& selectedParticleIDs = getSelectedParticleIDs();
	for (unsigned int i = 0; i < selectedParticleIDs.size(); i++)
	{
		FluidModel* model = sim->getFluidModel(i);

		for (unsigned int j=0; j < selectedParticleIDs[i].size(); j++)
		{
			selectedParticles[i][j] = model->getParticleIndex(selectedParticleIDs[i][j]);
		}
	}
}
