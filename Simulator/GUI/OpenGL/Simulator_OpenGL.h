#ifndef __Simulator_OpenGL_h__
#define __Simulator_OpenGL_h__

#include "SPlisHSPlasH/Common.h"
#include "GUI/OpenGL/Shader.h"
#include <vector>

namespace SPH 
{	
	class FluidModel;
	class BoundaryModel;
	class BoundaryModel_Akinci2012;

	class Simulator_OpenGL
	{
	protected:
		static Shader m_shader_vector;
		static Shader m_shader_scalar;
		static Shader m_shader_scalar_map;
		static Shader m_meshShader;
		static GLuint m_textureMap;
		/** Clipping plane (n, d) for particle rendering: particles x with
		 * n.dot(x) + d < 0 are not rendered. (0,0,0,0) disables clipping. */
		static Vector4f m_clipPlane;
		/** Slab thickness: if > 0, particles x with n.dot(x) + d > m_clipSlab are not rendered either. */
		static float m_clipSlab;

	public:
		static void setClipPlane(const Vector4f& plane) { m_clipPlane = plane; }
		static const Vector4f& getClipPlane() { return m_clipPlane; }
		static void setClipSlab(const float slab) { m_clipSlab = slab; }
		static float getClipSlab() { return m_clipSlab; }
		/** Color map with 256 RGB values (nullptr for type 0 = no color map). */
		static float const* getColorMap(const unsigned int colorMapType);
		Simulator_OpenGL();
		virtual ~Simulator_OpenGL();
		
		static void initShaders(const std::string &shaderPath);
		static void destroyShaders();
		static Shader& getShaderVector() { return m_shader_vector; }
		static Shader& getShaderScalar() { return m_shader_scalar; }
		static Shader& getMeshShader() { return m_meshShader; }
		static void meshShaderBegin(const float *col);
		static void meshShaderEnd();
		static void pointShaderBegin(Shader *shader, const Real particleRadius, const float *col, const Real minVal, const Real maxVal, const bool useTexture = false, float const* color_map = nullptr);
		static void pointShaderEnd(Shader *shader, const bool useTexture = false);
		static void renderFluid(FluidModel *model, float *fluidColor, 
			const unsigned int colorMapType, const bool useScalarField, const std::vector<float>& scalarField,
			const Real renderMinValue, const Real renderMaxValue);
		static void renderSelectedParticles(FluidModel *model, const std::vector<std::vector<unsigned int>>& selectedParticles,
			const unsigned int colorMapType, 
			const Real renderMinValue, const Real renderMaxValue);
		/** Render a subset of a particle set (given by indices) with a constant color.
		 * The particles are rendered with the radius particleRadius*radiusScale. */
		static void renderParticleSubset(const Vector3r *positions, const unsigned int numPositions,
			const std::vector<unsigned int> &indices, const float *col, const Real radiusScale = 1.0);
		static void renderBoundary(BoundaryModel *model, const float *col);
		static void renderBoundaryParticles(BoundaryModel_Akinci2012 *model, const float *col,
			const Real renderMinValue, const Real renderMaxValue);
	};
}

#endif