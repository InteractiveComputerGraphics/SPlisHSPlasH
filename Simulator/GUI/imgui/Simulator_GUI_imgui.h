#ifndef __Simulator_GUI_imgui_h__
#define __Simulator_GUI_imgui_h__

#include "SPlisHSPlasH/Common.h"
#include "../Simulator_GUI_Base.h"
#include <vector>
#include <set>
#include <string>

struct ImFont;
struct ImGuiContext;
struct ImGuiSettingsHandler;
struct ImGuiTextBuffer;

namespace SPH 
{	
	struct UserSettings
	{
		int scaleIndex;
		int win_x, win_y;
		int win_width, win_height;
		bool vsync;
		bool alt_camera;
		bool show_log_window;
		bool show_particle_info_window;
		bool show_statistics_window;
		bool stats_record_in_background;
		bool maximized;
		int log_filter;

		UserSettings() { win_x = 0; win_y = 0; win_width = 1280; win_height = 960; scaleIndex = 0; vsync = false; alt_camera = false; maximized = false; log_filter = 1; show_log_window = true; show_particle_info_window = false; show_statistics_window = false; stats_record_in_background = false; }
	};

	class LogWindow;

	class Simulator_GUI_imgui : public Simulator_GUI_Base
	{
		public:
			Simulator_GUI_imgui(SimulatorBase *base);
			virtual ~Simulator_GUI_imgui();

		protected:
			unsigned int m_currentFluidModel;
			Vector3r m_oldMousePos;
			std::vector<std::string> m_colorFieldNames;
			std::vector<std::vector<unsigned int>> m_selectedParticles;	
			std::vector<std::vector<unsigned int>> m_selectedParticleIDs;
			std::vector<ImFont*> m_fonts;
			std::vector<ImFont*> m_fonts2;
			std::vector<float> m_scales;
			unsigned int m_currentScaleIndex;
			bool m_vsync;
			bool m_alt_camera;
			bool m_showLogWindow;
			bool m_showParticleInfoWindow = false;
			ImGuiContext* m_context;
			UserSettings m_userSettings;
			unsigned int m_dockSpaceId;
			bool m_iniFound;
			LogWindow* m_logWindow;
			const float m_baseSize = 15.0f;

			// clipping plane for the particle visualization
			bool m_clipEnabled = false;
			int m_clipAxis = 1;					// normal of the plane: 0 = x, 1 = y, 2 = z
			bool m_clipFlip = false;			// false: show particles above the plane, true: below
			bool m_clipShowOutline = true;		// draw the outline of the plane
			float m_clipPosition = 0.0f;		// position of the plane along the axis
			Vector3r m_clipBoxMin = Vector3r::Zero();	// bounding box of the scene (slider range, outline)
			Vector3r m_clipBoxMax = Vector3r::Zero();
			bool m_clipBoxValid = false;
			bool m_clipSlab = false;			// slab mode: only a layer above the plane is visible
			float m_clipSlabThickness = 0.0f;	// thickness of the slab (0: initialized when enabled)

			// color bar with the color map and its range in the 3D view
			bool m_showColorBar = true;

			// arrows (glyphs) for a vector field
			bool m_showArrows = false;
			std::string m_arrowField = "velocity";
			int m_arrowParticles = 0;			// 0: selected particles, 1: all particles (every n-th)
			int m_arrowStride = 10;				// every n-th particle (all particles)
			float m_arrowScale = 0.0f;			// arrow length = scale * |v| (0: determined automatically)
			bool m_arrowNormalize = false;		// all arrows have the same length

			// camera: rotate around / follow the selected particles
			bool m_followSelection = false;

			// plot of a field value of one selected particle over time
			int m_plotFluid = -1;					// fluid model of the plotted particle (-1: none)
			unsigned int m_plotParticleId = 0;		// ID of the plotted particle (index changes when sorting)
			std::string m_plotField;				// name of the plotted field
			int m_plotComponent = 3;				// vector component: 0-2 = x,y,z, 3 = norm
			std::vector<double> m_plotTimes;
			std::vector<double> m_plotValues;
			bool m_plotAutoFit = true;				// fit the axes to the data in each frame
			/** Additional curve in the particle plot ("pinned": independent of the selection). */
			struct PlotSeries
			{
				int fluid;
				unsigned int id;
				std::string field;
				int component;
				std::string label;
				std::vector<double> times;
				std::vector<double> values;
			};
			std::vector<PlotSeries> m_plotPinned;
			unsigned int m_timeStepCBId = 0;		// ID of the time step callback (plot, statistics, stop conditions)

			/** Statistics of a fluid model in the current simulation step. */
			struct FluidStatistics
			{
				unsigned int numParticles = 0;
				Real avgDensityError = 0;			// average compression max(rho-rho0, 0)/rho0
				Real maxDensityError = 0;			// maximal compression
				unsigned int maxDensityErrorIndex = 0;
				Real maxVelocity = 0;
				unsigned int maxVelocityIndex = 0;
				unsigned int numInvalid = 0;		// particles with NaN/Inf in position, velocity or density
				unsigned int firstInvalidIndex = 0;
			};

			// simulation statistics over time
			bool m_showStatisticsWindow = false;
			std::vector<std::string> m_statNames;				// names of the recorded quantities
			std::vector<std::vector<double>> m_statValues;		// values of each quantity per step
			std::vector<double> m_statTimes;
			std::vector<double> m_statMin;						// running min./max. of each quantity
			std::vector<double> m_statMax;
			std::set<std::string> m_statPlotted;				// names of the plotted quantities
			bool m_statPlotDefaults = true;						// select the default plots when the quantities are known
			bool m_statAutoFit = true;
			bool m_statRecordInBackground = false;				// record also if the window is closed

			// trajectories of the selected particles (identified by the particle ID)
			struct Trajectory
			{
				unsigned int fluidModelIndex;
				unsigned int id;
				std::vector<Vector3r> points;
			};
			bool m_showTrajectories = false;
			int m_trajectoryMaxPoints = 2000;		// max. number of points per trajectory (older points are removed)
			static constexpr unsigned int m_maxTrajectories = 50;
			std::vector<Trajectory> m_trajectories;

			// histogram of the color field
			bool m_histEnabled = false;			// histogram is only computed if enabled
			int m_histFluid = 0;
			int m_histBins = 50;
			bool m_histShaderRange = false;		// range: false = min/max of the data, true = color map range
			bool m_histSelectedOnly = false;
			bool m_histVisibleOnly = false;		// ignore particles hidden by the clipping plane
			bool m_histLogScale = false;
			std::vector<double> m_histCenters;	// bin centers
			std::vector<double> m_histCounts;
			double m_histBinWidth = 1.0;
			size_t m_histNumValues = 0;
			size_t m_histNumBelow = 0;			// values outside of the range (only for the color map range)
			size_t m_histNumAbove = 0;
			double m_histMin = 0, m_histMax = 0, m_histMean = 0, m_histStdDev = 0;
			std::string m_histKey;				// settings of the cached histogram
			std::vector<std::vector<unsigned int>> m_histSelection;

			// stop conditions: pause the simulation and select the particle which caused the stop
			bool m_stopOnInvalid = true;			// NaN or Inf in position, velocity or density
			bool m_stopOnVelocity = false;
			float m_stopMaxVelocity = 10.0f;
			bool m_stopOnDensityError = false;
			float m_stopMaxDensityError = 5.0f;		// in percent
			bool m_stopFocus = true;				// focus the camera on the particle
			bool m_stopShowInfo = true;				// open the particle info window

			// neighbors of the selected particles (all particles within the support radius)
			struct NeighborInfo
			{
				bool valid = false;						// neighbors were determined for this particle
				unsigned int numFluidNeighbors = 0;		// without the particle itself
				unsigned int numBoundaryNeighbors = 0;	// boundary particles (Akinci2012)
				Real minDistance = 0;					// distance to the nearest neighbor (0: no neighbors)
			};
			bool m_showNeighbors = false;
			static constexpr unsigned int m_maxNeighborParticles = 10;		// neighbors are determined for the first 10 selected particles
			std::vector<std::vector<NeighborInfo>> m_neighborInfo;		// per fluid model and selected particle
			std::vector<std::vector<unsigned int>> m_fluidNeighbors;		// per fluid model: indices of all neighbors (rendering)
			std::vector<std::vector<unsigned int>> m_boundaryNeighbors;	// per boundary model: indices of all neighbors (rendering)
			std::vector<std::vector<unsigned int>> m_neighborSelection;	// selection for which the neighbors were determined
			Real m_neighborTime = -1;									// time at which the neighbors were determined

			std::vector<std::vector<unsigned int>>& getSelectedParticles() { return m_selectedParticles; }
			std::vector<std::vector<unsigned int>>& getSelectedParticleIDs() { return m_selectedParticleIDs; }
			void initImgui();
			void initStyle();
			void initImguiParameters();
			void renderBoundary();
			void particleInfo();
			void drawParticleInfoWindow();
			void drawParticlePlot();
			bool getPlotValue(Real &value);
			/** Value of a field of a particle (vector: component 0-2 or norm (3), other non-scalar fields: norm). */
			bool getParticleValue(const int fluid, const unsigned int id, const std::string &fieldName, const int component, Real &value);
			/** Name of the plotted quantity: field + component, optionally with fluid model and particle ID. */
			std::string getPlotLabel(const int fluid, const unsigned int id, const std::string &fieldName, const int component, const bool withParticle);
			void pinCurrentPlot();
			void clearAllPlots();
			void clearPlot();
			/** Records the plotted particle value after each simulation step. */
			void recordPlotValue();
			/** Time step callback: plot data, statistics and stop conditions. */
			void timeStepCallback();

			/** Defines which statistics are computed (only the required ones to save time). */
			struct StatisticsRequest
			{
				bool invalid = false;		// NaN/Inf check
				bool velocity = false;		// max. velocity
				bool density = false;		// density error
			};
			void computeFluidStatistics(const unsigned int fluidModelIndex, const StatisticsRequest &request, FluidStatistics &stats);
			void recordStatistics(const std::vector<FluidStatistics> &stats);
			void clearStatistics();
			/** Returns the file name for a CSV export (file dialog if available, otherwise in the output directory). */
			std::string getCSVFileName(const std::string &defaultName);
			void exportParticlePlotCSV();
			void exportStatisticsCSV();
			void updateHistogram();
			void drawHistogramFrame();
			void drawStatisticsWindow();
			void checkStopConditions(const std::vector<FluidStatistics> &stats);
			bool stopConditionsActive() const { return m_stopOnInvalid || m_stopOnVelocity || m_stopOnDensityError; }
			void createStopConditionsGUI();
			void selectSingleParticle(const unsigned int fluidModelIndex, const unsigned int index);

			void syncTrajectories();
			void recordTrajectories();
			void renderTrajectories();
			void createTrajectoriesGUI();

			void updateNeighbors();
			void clearNeighbors();
			void createNeighborsGUI();
			void renderNeighbors();
			const NeighborInfo* getNeighborInfo(const unsigned int fluidModelIndex, const unsigned int selectionIndex) const;

			void drawColorBar();
			/** Calls fct(fluidModelIndex, particleIndex, vector) for all visible particles which get an arrow. */
			void forEachArrow(const std::function<void(const unsigned int, const unsigned int, const Vector3r&)> &fct);
			void autoScaleArrows();
			void renderArrows();
			void createArrowsGUI();
			void createClipPlaneGUI();
			void fitClipPlaneToScene(const bool centerPlane);
			Vector4r getClipPlane() const;
			/** Slab thickness (0: no slab, see Selection::isClipped). */
			Real getClipSlab() const;
			void renderClipPlaneOutline();
			void moveClipPlaneToSelection();
			void selectParticleWithExtremeValue(const unsigned int fluidModelIndex, const bool selectMax);

			bool getSelectionCenter(Vector3r &center, Real &radius);
			void focusOnSelection();
			void resetRotationCenter();
			void createCameraGUI();

			static void selection(const Vector2i &start, const Vector2i &end, void *clientData);
			static void mouseMove(int x, int y, void *clientData);

			void switchPause();
			static void switchDrawMode();
				
			void destroy();

			static void writeIni(ImGuiContext* ctx, ImGuiSettingsHandler* handler, ImGuiTextBuffer* out_buf);
			static void readIni(ImGuiContext* ctx, ImGuiSettingsHandler* handler, void* entry, const char* line);
			static void* readOpenIni(ImGuiContext* ctx, ImGuiSettingsHandler* handler, const char* name);
			static void applySettings(ImGuiContext* ctx, ImGuiSettingsHandler* handler);
			bool alignedButton(const char* label, float alignment = 0.5f);
			void createMenuBar();


		public:
			virtual void init(const char *name);
			virtual void initParameterGUI();
			virtual void initSimulationParameterGUI();
			virtual void render();
			virtual void reset();
			virtual void update();
			virtual void cleanup();
			virtual void run();
			virtual void stop();
			virtual void addKeyFunc(int key, int modifiers, std::function<void()> const& func);
			virtual void updateZSort();

			void createSimulationParameterGUI();
	};
}

#endif