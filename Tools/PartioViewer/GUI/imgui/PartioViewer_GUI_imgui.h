#ifndef __PartioViewer_GUI_imgui_h__
#define __PartioViewer_GUI_imgui_h__

#include "SPlisHSPlasH/Common.h"
#include "../PartioViewer_GUI_Base.h"
#include <vector>

namespace SPH 
{	
	class PartioViewer;

	class PartioViewer_GUI_imgui : public PartioViewer_GUI_Base
	{
		public:
			PartioViewer_GUI_imgui(PartioViewer *viewer);
			virtual ~PartioViewer_GUI_imgui();

		protected:
			PartioViewer *m_viewer;
			unsigned int m_currentFluidModel;			
			bool m_renderWalls;
			bool m_showBBox;
			Vector3r m_camPos;
			Vector3r m_camLookat;
			/** maps the index in the color field list of the GUI to the partio attribute index */
			std::map<int, int> m_mapColorField2Attr;
			bool m_rebuildParameters;
			// camera: rotate around / follow the selected particles
			bool m_followSelection;

			void initImgui();
			void initImguiParameters();
			void createParameters();
			void renderScene();
			void determineMinMaxValues();

			bool getSelectionCenter(Vector3r &center, Real &radius);
			void focusOnSelection();
			void resetRotationCenter();
			void createCameraGUI();
			void selectParticleWithExtremeValue(const unsigned int fluidIndex, const bool selectMax);

			static void selection(const Vector2i &start, const Vector2i &end, void *clientData);				   

			void destroy();
			void createSimulationParameterGUI();

		public:
			virtual void init();
			virtual void initParameterGUI();
			virtual void addOptions(cxxopts::Options &options);
			virtual void parseOptions(cxxopts::ParseResult &result);
			virtual void render();
			virtual void update();
			virtual void cleanup();
			virtual void run();
			virtual void stop();
			virtual unsigned int getWidth() const;
			virtual unsigned int getHeight() const;
	};
}

#endif