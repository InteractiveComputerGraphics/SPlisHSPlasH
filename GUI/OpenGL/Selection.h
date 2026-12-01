#ifndef __SELECTION_H__
#define __SELECTION_H__

#include "SPlisHSPlasH/Common.h"
#include "MiniGL.h"

#ifdef WIN32
#define NOMINMAX
#include "windows.h"
#endif

#ifdef __APPLE__
#include <OpenGL/GL.h>
#else
#include "GL/gl.h"
#endif

#include <vector>
#include <limits>


namespace SPH
{
	class Selection
	{
	public:
		Selection(){}
		~Selection(){}

		struct SelectionPlane
		{
			Vector3r normal;
			Real d;
		};

		/** Returns true if the point p is clipped by the plane (n, d), i.e. n.dot(p) + d < 0.
		 * clipPlane == nullptr means no clipping. If clipSlab > 0, only a slab of this
		 * thickness above the plane is visible, i.e. points with n.dot(p) + d > clipSlab are
		 * clipped as well (n must be normalized). */
		static bool isClipped(const Vector3r &p, const Vector4r *clipPlane, const Real clipSlab = 0)
		{
			if (clipPlane == nullptr)
				return false;
			const Real d = clipPlane->head<3>().dot(p) + (*clipPlane)[3];
			return (d < static_cast<Real>(0.0)) || ((clipSlab > static_cast<Real>(0.0)) && (d > clipSlab));
		}

		/** Select all particles inside the screen rectangle. Particles which are
		 * clipped by the optional clipPlane/clipSlab (i.e. not rendered) are ignored. */
		template<typename PositionIteratorType>
		static void selectRect(const Eigen::Vector2i &start, const Eigen::Vector2i &end, const PositionIteratorType &posBegin, const PositionIteratorType &posEnd, std::vector<unsigned int> &hits,
			const Vector4r *clipPlane = nullptr, const Real clipSlab = 0)
		{
			int ip1y = end[1];
			int ip2y = start[1];
			int ileft = end[0] > start[0] ?	start[0] : end[0];
			int iright = end[0] < start[0] ? start[0] : end[0];
			int itop = ip1y > ip2y ? ip1y : ip2y;
			int ibottom = ip1y < ip2y ? ip1y : ip2y;

			float left = (float)ileft * MiniGL::getDevicePixelRatio();
			float right = (float)iright * MiniGL::getDevicePixelRatio();
			float top = (float)itop * MiniGL::getDevicePixelRatio();
			float bottom = (float)ibottom * MiniGL::getDevicePixelRatio();

			if (left != right && top != bottom)
			{
				GLint viewport[4];
				glGetIntegerv(GL_VIEWPORT, viewport);

				float zNear = MiniGL::getZNear();
				float zFar = MiniGL::getZFar();
				Vector3r vector0, vector1, vector2, vector3, vector4, vector5;
				MiniGL::unproject(Vector3r(left, viewport[3] - top, zNear), vector0);
				MiniGL::unproject(Vector3r(left, viewport[3] - top, zFar), vector1);
				MiniGL::unproject(Vector3r(left, viewport[3] - bottom, zNear), vector2);
				MiniGL::unproject(Vector3r(right, viewport[3] - top, zNear), vector3);
				MiniGL::unproject(Vector3r(right, viewport[3] - bottom, zNear), vector4);
				MiniGL::unproject(Vector3r(right, viewport[3] - bottom, zFar), vector5);

				SelectionPlane plane[4];
				plane[0].normal = (vector3-vector0).cross(vector1-vector0);
				plane[0].d = -plane[0].normal.dot(vector0);
				plane[1].normal = (vector5-vector4).cross(vector3-vector4);
				plane[1].d = -plane[1].normal.dot(vector4);
				plane[2].normal = (vector2-vector4).cross(vector5-vector4);
				plane[2].d = -plane[2].normal.dot(vector4);
				plane[3].normal = (vector1-vector0).cross(vector2-vector0);
				plane[3].d = -plane[3].normal.dot(vector0);

				processSelectionHits(plane, posBegin, posEnd, hits, clipPlane, clipSlab);
			}
		}

		/** Pick the particle under the mouse cursor which is nearest to the camera.
		 * A ray is cast from the camera through the mouse position (window
		 * coordinates as delivered by GLFW) and intersected with all particles,
		 * which are treated as spheres with the given radius.
		 * Note that posEnd is inclusive (it points to the last particle).
		 * Returns true if a particle was hit. In this case hit contains the
		 * index of the particle and t the ray parameter of the first intersection
		 * (smaller t = closer to the camera). t is comparable between multiple
		 * calls with the same mouse position, e.g. for different fluid models.
		 * Particles which are clipped by the optional clipPlane (i.e. not rendered)
		 * are ignored. */
		template<typename PositionIteratorType>
		static bool pickParticle(const Eigen::Vector2i &mousePos, const PositionIteratorType &posBegin, const PositionIteratorType &posEnd,
			const Real radius, unsigned int &hit, Real &t, const Vector4r *clipPlane = nullptr, const Real clipSlab = 0)
		{
			GLint viewport[4];
			glGetIntegerv(GL_VIEWPORT, viewport);

			const Real dpr = static_cast<Real>(MiniGL::getDevicePixelRatio());
			const Real mx = static_cast<Real>(mousePos[0]) * dpr;
			const Real my = static_cast<Real>(viewport[3]) - static_cast<Real>(mousePos[1]) * dpr;

			// ray from the near plane (window z = 0) to the far plane (window z = 1)
			Vector3r rayStart, rayEnd;
			MiniGL::unproject(Vector3r(mx, my, 0.0), rayStart);
			MiniGL::unproject(Vector3r(mx, my, 1.0), rayEnd);
			const Vector3r rayDir = (rayEnd - rayStart).normalized();

			const Real r2 = radius * radius;
			Real tMin = std::numeric_limits<Real>::max();
			bool found = false;

			PositionIteratorType posIter = posBegin;
			unsigned int index = 0;
			while (true)
			{
				const Vector3r p((*posIter)[0], (*posIter)[1], (*posIter)[2]);
				// ray-sphere intersection
				const Vector3r v = p - rayStart;
				const Real tc = v.dot(rayDir);					// ray parameter of the closest point to the center
				const Real d2 = v.squaredNorm() - tc * tc;		// squared distance between center and ray
				if ((d2 <= r2) && !isClipped(p, clipPlane, clipSlab))
				{
					const Real tHit = tc - sqrt(r2 - d2);		// first intersection with the sphere
					// ignore particles in front of the near plane
					if ((tHit >= static_cast<Real>(0.0)) && (tHit < tMin))
					{
						tMin = tHit;
						hit = index;
						found = true;
					}
				}
				index++;

				if (posIter == posEnd)
					break;
				posIter++;
			}
			if (found)
				t = tMin;
			return found;
		}

		template<typename PositionIteratorType>
		static void processSelectionHits(SelectionPlane *planes, const PositionIteratorType &posBegin, const PositionIteratorType &posEnd, std::vector<unsigned int> &hits,
			const Vector4r *clipPlane = nullptr, const Real clipSlab = 0)
		{
			/////determine selected vertices//////////
			PositionIteratorType posIter;
			unsigned int index = 0;
			posIter = posBegin;
			while (true)
			{
				const Vector3r p((*posIter)[0], (*posIter)[1], (*posIter)[2]);
				bool inQuad = !isClipped(p, clipPlane, clipSlab);
				for (int j = 0; j < 4; ++j)
				{
					const Real d = planes[j].normal.dot(p) + planes[j].d;
					inQuad &= (d < 0);
					if (!inQuad)
						break;
				}
				if (inQuad)
				{
					hits.push_back(index);			
				}
				index++;

				if (posIter == posEnd)
					break;
				posIter++;
			}
		}
	};
}

#endif
