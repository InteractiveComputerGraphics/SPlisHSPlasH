#include "PartioViewer_GUI_imgui.h"
#include "GUI/OpenGL/MiniGL.h"
#include "GUI/imgui/imguiParameters.h"
#include "SPlisHSPlasH/Simulation.h"
#include "../../PartioViewer.h"
#include "../OpenGL/PartioViewer_OpenGL.h"
#include "GUI/OpenGL/Selection.h"
#include "Utilities/FileSystem.h"
#include "Utilities/Logger.h"

#include "imgui.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>


using namespace SPH;


PartioViewer_GUI_imgui::PartioViewer_GUI_imgui(PartioViewer *viewer) :
	PartioViewer_GUI_Base()
{	
	m_viewer = viewer;
	m_simulatorBase = nullptr;
	m_currentFluidModel = 0;
	m_renderWalls = false;
	m_showBBox = false;
	m_camPos = Vector3r(0.0, 3.0, 10.0);
	m_camLookat = Vector3r(0, 0, 0);
	m_followSelection = false;
	m_rebuildParameters = false;
}

PartioViewer_GUI_imgui::~PartioViewer_GUI_imgui(void)
{	
	imguiParameters::cleanup();
}

void PartioViewer_GUI_imgui::init()
{
	// OpenGL
	MiniGL::init(m_viewer->getWidth(), m_viewer->getHeight(), "Partio Viewer", false);
	MiniGL::initLights();
	MiniGL::setViewport(40.0, 0.1f, 500.0, m_camPos, m_camLookat);

	MiniGL::setSelectionFunc(selection, m_viewer);

	MiniGL::addKeyFunc(GLFW_KEY_I, 0, std::bind(&PartioViewer::particleInfo, m_viewer));
	MiniGL::addKeyFunc(GLFW_KEY_KP_ADD, 0, std::bind(&PartioViewer::nextFrame, m_viewer));
	MiniGL::addKeyFunc(GLFW_KEY_KP_SUBTRACT, 0, std::bind(&PartioViewer::prevFrame, m_viewer));
	MiniGL::addKeyFunc(GLFW_KEY_S, 0, std::bind(&PartioViewer::saveFrame, m_viewer));
	MiniGL::addKeyFunc(GLFW_KEY_V, 0, std::bind(&PartioViewer::generateVideo, m_viewer));
	MiniGL::addKeyFunc(GLFW_KEY_J, 0, std::bind(&PartioViewer::generateSequence, m_viewer));
	MiniGL::addKeyFunc(GLFW_KEY_SPACE, 0, [&] { m_viewer->setPause(!m_viewer->getPause()); });
	MiniGL::addKeyFunc(GLFW_KEY_R, 0, [&] { m_viewer->reset(); update();  });
	MiniGL::addKeyFunc(GLFW_KEY_M, 0, [&] { determineMinMaxValues(); });
	MiniGL::addKeyFunc(GLFW_KEY_F, 0, [&] { focusOnSelection(); });
	MiniGL::addKeyFunc(GLFW_KEY_F, GLFW_MOD_SHIFT, [&] { resetRotationCenter(); });

	MiniGL::setClientIdleFunc(std::bind(&PartioViewer::timeStep, m_viewer));	
	MiniGL::setClientDestroyFunc(std::bind(&PartioViewer_GUI_imgui::destroy, this));

	const int width = MiniGL::getWidth();
	const int height = MiniGL::getHeight();

	initImgui();
	initImguiParameters();

	MiniGL::addKeyboardFunc([](int key, int scancode, int action, int mods) -> bool { ImGui_ImplGlfw_KeyCallback(MiniGL::getWindow(), key, scancode, action, mods); return ImGui::GetIO().WantCaptureKeyboard; });
	MiniGL::addCharFunc([](int key, int action) -> bool { ImGui_ImplGlfw_CharCallback(MiniGL::getWindow(), key); return ImGui::GetIO().WantCaptureKeyboard; });
	MiniGL::addMousePressFunc([](int button, int action, int mods) -> bool { ImGui_ImplGlfw_MouseButtonCallback(MiniGL::getWindow(), button, action, mods); return ImGui::GetIO().WantCaptureMouse; });
	MiniGL::addMouseWheelFunc([](int pos, double xoffset, double yoffset) -> bool { ImGui_ImplGlfw_ScrollCallback(MiniGL::getWindow(), xoffset, yoffset); return ImGui::GetIO().WantCaptureMouse; });
}

void PartioViewer_GUI_imgui::run()
{
	MiniGL::mainLoop();
}

void PartioViewer_GUI_imgui::stop()
{
	MiniGL::leaveMainLoop();
}

void PartioViewer_GUI_imgui::addOptions(cxxopts::Options &options)
{
 	options.add_options()
		("camPos", "Camera position (e.g. --camPos 0,1,5)", cxxopts::value<std::vector<Real>>()->default_value("0,3,10"))
		("camLookat", "Camera lookat (e.g. --camLookat 0,0,0)", cxxopts::value<std::vector<Real>>()->default_value("0,0,0"))
		("showBBox", "Show bounding box.")
 		;
}

void PartioViewer_GUI_imgui::parseOptions(cxxopts::ParseResult &result)
{
	if (result.count("camPos"))
		m_camPos = Vector3r(result["camPos"].as<std::vector<Real>>().data());

	if (result.count("camLookat"))
		m_camLookat = Vector3r(result["camLookat"].as<std::vector<Real>>().data());

	m_showBBox = result.count("showBBox") != 0;
}

void PartioViewer_GUI_imgui::initImgui()
{
	// Setup Dear ImGui context
	IMGUI_CHECKVERSION();
	ImGui::CreateContext();
	ImGuiIO& io = ImGui::GetIO(); (void)io;

	// Setup Dear ImGui style
	ImGui::StyleColorsDark();

	ImGuiStyle* style = &ImGui::GetStyle();
	ImVec4* colors = style->Colors;
	colors[ImGuiCol_Text] = ImVec4(1.00f, 1.00f, 1.00f, 1.00f);
	colors[ImGuiCol_WindowBg] = ImVec4(0.1f, 0.1f, 0.1f, 0.8f);
	style->FrameBorderSize = 0.5f;
	style->FrameRounding = 3.0f;
	style->TabBorderSize = 1.0f;

	std::string font = Utilities::FileSystem::normalizePath(m_viewer->getExePath() + "/resources/fonts/Roboto-Medium.ttf");
	//std::string font = Utilities::FileSystem::normalizePath(m_simulatorBase->getExePath() + "/resources/fonts/DroidSans.ttf");
	io.Fonts->AddFontFromFileTTF(font.c_str(), 15.0f);

	// Setup Platform/Renderer bindings
	ImGui_ImplGlfw_InitForOpenGL(MiniGL::getWindow(), false);
	const char* glsl_version = "#version 330";
	ImGui_ImplOpenGL3_Init(glsl_version);
}


void PartioViewer_GUI_imgui::initImguiParameters()
{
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
	imguiParameters::addParam("Visualization", "", wireframeParam);

	imguiParameters::imguiCustomParameter* cameraParam = new imguiParameters::imguiCustomParameter();
	cameraParam->label = "Camera";
	cameraParam->drawFct = [this]() { createCameraGUI(); };
	imguiParameters::addParam("Visualization", "Camera", cameraParam);
}

void PartioViewer_GUI_imgui::initParameterGUI()
{
	createParameters();

	PartioViewer_OpenGL::initShaders(m_viewer->getExePath() + "/resources/shaders");

	MiniGL::setClientSceneFunc(std::bind(&PartioViewer_GUI_imgui::renderScene, this));
}

void PartioViewer_GUI_imgui::createParameters()
{
	m_rebuildParameters = false;
	imguiParameters::cleanup();

	initImguiParameters();

	imguiParameters::imguiNumericParameter<unsigned int>* uparam = new imguiParameters::imguiNumericParameter<unsigned int>();
	uparam->description = "Current frame index";
	uparam->label = "Frame index";
	uparam->minValue = 0;
	uparam->getFct = [this]() -> int { return m_viewer->getFrameIndex(); };
	uparam->setFct = [this](int v) { m_viewer->setFrame(v); };
	imguiParameters::addParam("General", "General", uparam);


	imguiParameters::imguiNumericParameter<Real>* rparam = new imguiParameters::imguiNumericParameter<Real>();
	rparam->description = "Particle radius";
	rparam->label = "Particle radius";
	rparam->minValue = 0.001;
	rparam->getFct = [this]() -> Real { return m_viewer->getParticleRadius(); };
	rparam->setFct = [this](Real v) { m_viewer->setParticleRadius(v); };
	imguiParameters::addParam("General", "General", rparam);

	imguiParameters::imguiBoolParameter *bparam = new imguiParameters::imguiBoolParameter();
	bparam->description = "Render walls";
	bparam->label = "Render walls";
	bparam->getFct = [this]() -> bool { return m_renderWalls; };
	bparam->setFct = [this](bool v) { m_renderWalls = v; };
	imguiParameters::addParam("Visualization", "", bparam);

	bparam = new imguiParameters::imguiBoolParameter();
	bparam->description = "Show bounding box";
	bparam->label = "Show bounding box";
	bparam->getFct = [this]() -> bool { return m_showBBox; };
	bparam->setFct = [this](bool v) { m_showBBox = v; };
	imguiParameters::addParam("Visualization", "", bparam);

	bparam = new imguiParameters::imguiBoolParameter();
	bparam->description = "Use plane";
	bparam->label = "Use plane";
	bparam->getFct = [this]() -> bool { return m_viewer->getUsePlane(); };
	bparam->setFct = [this](bool v) { m_viewer->setUsePlane(v); if (v) m_viewer->updateData();  };
	imguiParameters::addParam("Visualization", "", bparam);

	imguiParameters::imguiVec3fParameter* vparam = new imguiParameters::imguiVec3fParameter();
	vparam->description = "Plane point";
	vparam->label = "Plane point";
	vparam->getFct = [this]() -> Eigen::Vector3f { return m_viewer->getPlanePoint(); };
	vparam->setFct = [this](Eigen::Vector3f &v) { m_viewer->setPlanePoint(v); if (m_viewer->getUsePlane()) m_viewer->updateData(); };
	imguiParameters::addParam("Visualization", "", vparam);

	vparam = new imguiParameters::imguiVec3fParameter();
	vparam->description = "Plane normal";
	vparam->label = "Plane normal";
	vparam->getFct = [this]() -> Eigen::Vector3f { return m_viewer->getPlaneNormal(); };
	vparam->setFct = [this](Eigen::Vector3f& v) { m_viewer->setPlaneNormal(v); if (m_viewer->getUsePlane()) m_viewer->updateData(); };
	imguiParameters::addParam("Visualization", "", vparam);
 

	std::vector<SPH::Fluid>& fluids = m_viewer->getFluids();

	if (fluids.size() > 0)
	{
		// Select fluid model
		{
			imguiParameters::imguiEnumParameter* param = new imguiParameters::imguiEnumParameter();
			param->description = "Select a fluid model to set its parameters below.";
			param->label = "Current fluid model";
			for (unsigned int j = 0; j < fluids.size(); j++)
			{
				param->items.push_back(Utilities::FileSystem::getFileName(fluids[j].inputFile));
			}
			param->getFct = [this]() -> int { return m_currentFluidModel; };
			// the color field list depends on the attributes of the selected fluid model,
			// so the GUI is rebuilt (deferred, since this parameter is deleted by the rebuild)
			param->setFct = [this](int v) { m_currentFluidModel = v; m_rebuildParameters = true; };
			imguiParameters::addParam("Visualization", "", param);
		}
	
		// show GUI only for currently selected fluid model
		if (fluids[m_currentFluidModel].partioData)
		{
			m_mapColorField2Attr.clear();
			imguiParameters::imguiEnumParameter* eparam = new imguiParameters::imguiEnumParameter();
			eparam->description = "Choose vector or scalar field for particle coloring.";
			eparam->label = "Color field";

			bool found = false;
			int idx = 0;
			for (int i = 0; i < fluids[m_currentFluidModel].partioData->numAttributes(); i++)
			{
				Partio::ParticleAttribute attr;
				fluids[m_currentFluidModel].partioData->attributeInfo(i, attr);
				if ((attr.type == Partio::FLOAT) || (attr.type == Partio::VECTOR) || (attr.type == Partio::INT))
				{
					m_mapColorField2Attr[idx] = i;
					eparam->items.push_back(attr.name);
					idx++;
				}
			}

			// m_colorField stores the partio attribute index, the GUI list contains
			// only the attributes which can be used for coloring -> map between both
			eparam->getFct = [this]() -> int {
				const unsigned int attrIndex = m_viewer->getFluids()[m_currentFluidModel].m_colorField;
				for (const auto& entry : m_mapColorField2Attr)
				{
					if (entry.second == static_cast<int>(attrIndex))
						return entry.first;
				}
				return 0;
			};
			eparam->setFct = [this](int v) {
				auto it = m_mapColorField2Attr.find(v);
				if (it == m_mapColorField2Attr.end())
					return;
				m_viewer->getFluids()[m_currentFluidModel].m_colorField = it->second;
				determineMinMaxValues();
				m_viewer->updateScalarField();
			};
			imguiParameters::addParam("Visualization", "", eparam);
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
			param->getFct = [this]() -> int { return m_viewer->getFluids()[m_currentFluidModel].m_colorMapType; };
			param->setFct = [this](int v) { m_viewer->getFluids()[m_currentFluidModel].m_colorMapType = v; };
			imguiParameters::addParam("Visualization", "", param);
		}

		// Select color min/max value
		{
			imguiParameters::imguiNumericParameter<Real>* param1 = new imguiParameters::imguiNumericParameter<Real>();
			param1->description = "Minimal value used for color-coding the color field in the rendering process.";
			param1->label = "Min. value (shader)";
			param1->getFct = [this]() -> Real { return m_viewer->getFluids()[m_currentFluidModel].m_renderMinValue; };
			param1->setFct = [this](Real v) { m_viewer->getFluids()[m_currentFluidModel].m_renderMinValue = v; };
			imguiParameters::addParam("Visualization", "", param1);

			imguiParameters::imguiNumericParameter<Real>* param2 = new imguiParameters::imguiNumericParameter<Real>();
			param2->description = "Maximal value used for color-coding the color field in the rendering process.";
			param2->label = "Max. value (shader)";
			param2->getFct = [this]() -> Real { return  m_viewer->getFluids()[m_currentFluidModel].m_renderMaxValue; };
			param2->setFct = [this](Real v) { m_viewer->getFluids()[m_currentFluidModel].m_renderMaxValue = v; };
			imguiParameters::addParam("Visualization", "", param2);

			// buttons in one row: rescale, select particle with max./min. value
			imguiParameters::imguiCustomParameter* param3 = new imguiParameters::imguiCustomParameter();
			param3->label = "Rescale";
			param3->drawFct = [this]() {
				if (ImGui::Button("Rescale"))
					determineMinMaxValues();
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
			imguiParameters::addParam("Visualization", "", param3);
		}
	}

	imguiParameters::imguiNumericParameter<int>* iparam = new imguiParameters::imguiNumericParameter<int>();
	iparam->description = "Start frame";
	iparam->label = "Start frame";
	iparam->minValue = 0;
	iparam->getFct = [this]() -> int { return m_viewer->getStartFrame(); };
	iparam->setFct = [this](int v) { m_viewer->setStartFrame(v); };
	imguiParameters::addParam("Export", "", iparam);

	iparam = new imguiParameters::imguiNumericParameter<int>();
	iparam->description = "End frame";
	iparam->label = "End frame";
	iparam->minValue = 0;
	iparam->getFct = [this]() -> int { return m_viewer->getEndFrame(); };
	iparam->setFct = [this](int v) { m_viewer->setEndFrame(v); };
	imguiParameters::addParam("Export", "", iparam);

	iparam = new imguiParameters::imguiNumericParameter<int>();
	iparam->description = "FPS";
	iparam->label = "FPS";
	iparam->minValue = 1;
	iparam->getFct = [this]() -> int { return m_viewer->getFPS(); };
	iparam->setFct = [this](int v) { m_viewer->setFPS(v); };
	imguiParameters::addParam("Export", "", iparam);
}

void PartioViewer_GUI_imgui::renderScene()
{
	PartioViewer_OpenGL::renderGrid();

	// camera follows the selected particles: move the rotation center (and with it the camera)
	if (m_followSelection)
	{
		Vector3r center;
		Real radius;
		if (getSelectionCenter(center, radius))
			MiniGL::setRotationCenter(center, false);
	}

	std::vector<SPH::Fluid>& fluids = m_viewer->getFluids();
	for (size_t i = 0; i < fluids.size(); i++)
	{
		float fluidColor[4] = { 0.3f, 0.5f, 0.9f, 1.0f };
		PartioViewer_OpenGL::hsvToRgb(0.61f - 0.1f*i, 0.66f, 0.9f, fluidColor);
		PartioViewer_OpenGL::render(fluids[i], m_viewer->getParticleRadius(), fluidColor, 
			fluids[i].m_colorMapType, fluids[i].m_colorField,
			m_viewer->getScalarField(i),
			fluids[i].m_renderMinValue, fluids[i].m_renderMaxValue, m_viewer->getUsePlane());
	}

	float boundaryColor[4] = { 0.4f, 0.4f, 0.4f, 1.0f };
	std::vector<SPH::Boundary>& boundaries = m_viewer->getBoundaries();
	for (size_t i = 0; i < boundaries.size(); i++)
	{
		PartioViewer_OpenGL::render(boundaries[i], m_renderWalls, boundaryColor);
	}
	// Render bounding box - fluid
	float col[4] = { 0.8,0.8,0.8,1 };
	if (m_showBBox)
		PartioViewer_OpenGL::renderAABB(m_viewer->getFluidBoundingBox(), col);

	update();
}

void PartioViewer_GUI_imgui::determineMinMaxValues()
{
	if (m_viewer->getFluids().size() > 0)
	{
		auto &fluid = m_viewer->getFluids()[m_currentFluidModel];
		const unsigned int nParticles = (unsigned int)fluid.partioData->numParticles();

		Partio::ParticleAttribute attr;
		fluid.partioData->attributeInfo(fluid.m_colorField, attr);

		float minValue = FLT_MAX;
		float maxValue = FLT_MIN;
		for (unsigned int i = 0u; i < nParticles; i++)
		{
			if (attr.type == Partio::VECTOR)
			{
				const Eigen::Map<const Eigen::Vector3f> vec(fluid.partioData->data<float>(attr, i));
				minValue = std::min(minValue, vec.norm());
				maxValue = std::max(maxValue, vec.norm());
			}
			else if (attr.type == Partio::FLOAT)
			{
				minValue = std::min(minValue, *fluid.partioData->data<float>(attr, i));
				maxValue = std::max(maxValue, *fluid.partioData->data<float>(attr, i));
			}
			else if (attr.type == Partio::INT)
			{
				minValue = std::min(minValue, static_cast<float>(*fluid.partioData->data<int>(attr, i)));
				maxValue = std::max(maxValue, static_cast<float>(*fluid.partioData->data<int>(attr, i)));
			}
		}
		fluid.m_renderMinValue = minValue;
		fluid.m_renderMaxValue = maxValue;
	}
}

void PartioViewer_GUI_imgui::render()
{
	MiniGL::viewport();
	renderScene();
	MiniGL::swapBuffers();
}

void PartioViewer_GUI_imgui::update()
{
	// rebuild the parameter GUI if requested (e.g. after the fluid model was changed)
	if (m_rebuildParameters)
		createParameters();

	// Start the Dear ImGui frame
	ImGui_ImplOpenGL3_NewFrame();
	ImGui_ImplGlfw_NewFrame();
	ImGui::NewFrame();

	createSimulationParameterGUI();

	// Rendering
	ImGui::Render();
	ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

void PartioViewer_GUI_imgui::cleanup()
{
	MiniGL::getKeyFunc().clear();
}

void PartioViewer_GUI_imgui::destroy()
{
	// Cleanup
	ImGui_ImplOpenGL3_Shutdown();
	ImGui_ImplGlfw_Shutdown();
	ImGui::DestroyContext();
	PartioViewer_OpenGL::destroyShaders();
}


void PartioViewer_GUI_imgui::selection(const Vector2i &start, const Vector2i &end, void *clientData)
{
	PartioViewer *viewer = (PartioViewer*)clientData;
	std::vector<SPH::Fluid>& fluids = viewer->getFluids();
	const bool singleClick = (start == end);
	int bestFluid = -1;
	unsigned int bestIndex = 0;
	Real bestT = std::numeric_limits<Real>::max();
	for (size_t i = 0; i < fluids.size(); i++)
	{
		fluids[i].selectedParticles.clear();
		size_t nParticles;
		if (viewer->getUsePlane())
			nParticles = fluids[i].visibleParticles.size();
		else
			nParticles = fluids[i].partioData->numParticles();

		if (nParticles != 0)
		{
			Partio::ParticleAttribute posAttr;
			fluids[i].partioData->attributeInfo(fluids[i].posIndex, posAttr);
			const float* partioX = fluids[i].partioData->data<float>(posAttr, 0);
			std::vector<Vector3r> x;
			x.resize(nParticles);
			for (int j = 0; j < nParticles; j++)
			{
				if (viewer->getUsePlane())
					x[j] = Eigen::Map<const Eigen::Vector3f>(&partioX[3 * fluids[i].visibleParticles[j]]).cast<Real>();
				else
					x[j] = Eigen::Map<const Eigen::Vector3f>(&partioX[3 * j]).cast<Real>();
			}

			if (singleClick)
			{
				// single click: find the particle under the mouse pointer
				// which is nearest to the camera
				unsigned int hit;
				Real t;
				if (Selection::pickParticle(start, x.begin(), x.end() - 1,
					viewer->getParticleRadius(), hit, t) && (t < bestT))
				{
					bestT = t;
					bestFluid = static_cast<int>(i);
					bestIndex = viewer->getUsePlane() ? fluids[i].visibleParticles[hit] : hit;
				}
			}
			else
			{
				// note: posEnd is inclusive -> pass iterator to last element
				Selection::selectRect(start, end, x.begin(),
					x.end() - 1,
					fluids[i].selectedParticles);

				if (viewer->getUsePlane())
				{
					for (size_t j = 0; j < fluids[i].selectedParticles.size(); j++)
						fluids[i].selectedParticles[j] = fluids[i].visibleParticles[fluids[i].selectedParticles[j]];
				}
			}
		}
	}

	if (singleClick && (bestFluid != -1))
		fluids[bestFluid].selectedParticles.push_back(bestIndex);

	// track the selection by particle IDs since the particle order can change between frames
	viewer->updateSelectedParticleIDs();
}

void PartioViewer_GUI_imgui::selectParticleWithExtremeValue(const unsigned int fluidIndex, const bool selectMax)
{
	std::vector<SPH::Fluid>& fluids = m_viewer->getFluids();
	if ((fluidIndex >= fluids.size()) || (fluids[fluidIndex].partioData == nullptr))
		return;
	SPH::Fluid &fluid = fluids[fluidIndex];
	const unsigned int nParticles = static_cast<unsigned int>(fluid.partioData->numParticles());

	// same values as used for the color-coding (e.g. norm of a vector attribute)
	const std::vector<float> &values = m_viewer->getScalarField(fluidIndex);
	if ((nParticles == 0) || (values.size() < nParticles))
		return;

	// if a plane is used, only the visible particles are considered
	const bool usePlane = m_viewer->getUsePlane();
	const unsigned int nCandidates = usePlane ? static_cast<unsigned int>(fluid.visibleParticles.size()) : nParticles;
	if (nCandidates == 0)
		return;

	unsigned int best = usePlane ? fluid.visibleParticles[0] : 0;
	for (unsigned int k = 1; k < nCandidates; k++)
	{
		const unsigned int i = usePlane ? fluid.visibleParticles[k] : k;
		if (selectMax ? (values[i] > values[best]) : (values[i] < values[best]))
			best = i;
	}

	// replace the current selection by this particle
	for (size_t i = 0; i < fluids.size(); i++)
		fluids[i].selectedParticles.clear();
	fluid.selectedParticles.push_back(best);
	// track the selection by particle IDs since the particle order can change between frames
	m_viewer->updateSelectedParticleIDs();

	Partio::ParticleAttribute attr;
	fluid.partioData->attributeInfo(fluid.m_colorField, attr);
	LOG_INFO << (selectMax ? "Max. " : "Min. ") << attr.name << ": " << values[best] << " (particle index: " << best << ")";
}

bool PartioViewer_GUI_imgui::getSelectionCenter(Vector3r &center, Real &radius)
{
	// bounding sphere (center of the bounding box) of all selected particles
	std::vector<SPH::Fluid>& fluids = m_viewer->getFluids();
	AlignedBox3r box;
	box.setEmpty();
	for (size_t i = 0; i < fluids.size(); i++)
	{
		if ((fluids[i].partioData == nullptr) || fluids[i].selectedParticles.empty())
			continue;
		Partio::ParticleAttribute posAttr;
		fluids[i].partioData->attributeInfo(fluids[i].posIndex, posAttr);
		const unsigned int nParticles = static_cast<unsigned int>(fluids[i].partioData->numParticles());
		for (size_t j = 0; j < fluids[i].selectedParticles.size(); j++)
		{
			const unsigned int index = fluids[i].selectedParticles[j];
			if (index < nParticles)
			{
				const float *x = fluids[i].partioData->data<float>(posAttr, index);
				box.extend(Vector3r(x[0], x[1], x[2]));
			}
		}
	}
	if (box.isEmpty())
		return false;
	center = box.center();
	radius = static_cast<Real>(0.5) * box.diagonal().norm();
	return true;
}

void PartioViewer_GUI_imgui::focusOnSelection()
{
	Vector3r center;
	Real radius;
	if (!getSelectionCenter(center, radius))
	{
		LOG_INFO << "Focus: no particles selected.";
		return;
	}

	// the selection (plus some margin) should fit on the screen,
	// but the camera should be at least a few particle diameters away
	const Real particleRadius = m_viewer->getParticleRadius();
	MiniGL::focusOnSphere(center, radius + particleRadius, static_cast<Real>(30.0) * particleRadius);
}

void PartioViewer_GUI_imgui::resetRotationCenter()
{
	m_followSelection = false;
	MiniGL::resetRotationCenter();
}

void PartioViewer_GUI_imgui::createCameraGUI()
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
		ImGui::SetTooltip("The camera follows the selected particles during playback.\nRequires an \"id\" attribute in the partio files.");

	const Vector3r &c = MiniGL::getRotationCenter();
	ImGui::TextDisabled("Rotation center: (%.3f, %.3f, %.3f)", (double)c[0], (double)c[1], (double)c[2]);
}

void PartioViewer_GUI_imgui::createSimulationParameterGUI()
{
	ImGui::SetNextWindowPos(ImVec2(10, 10), ImGuiCond_FirstUseEver);
	ImGui::SetNextWindowSize(ImVec2(390, 900), ImGuiCond_FirstUseEver);

	ImGui::Begin("Settings");
	ImGui::PushItemWidth(175);

	imguiParameters::createParameterGUI();

	ImGui::PopItemWidth();
	ImGui::End();
}

unsigned int PartioViewer_GUI_imgui::getWidth() const
{
	return MiniGL::getWidth();
}

unsigned int PartioViewer_GUI_imgui::getHeight() const
{
	return MiniGL::getHeight();
}
