#version 330

uniform mat4 modelview_matrix;
uniform mat4 projection_matrix;

uniform float radius;
uniform float viewport_width;
// clipping plane (n, d): particles with dot(n, x) + d < 0 are not rendered
// (vec4(0) = no clipping, which is also the default if the uniform is not set)
uniform vec4 clip_plane;
// slab thickness: if > 0, particles with dot(n, x) + d > clip_slab are not rendered either
uniform float clip_slab;

layout (location = 0) in vec3 position;
layout (location = 1) in vec3 vector_field;

out block
{
	flat vec3 mv_pos;
	flat float scalar_field;
}
Out;

void main()
{
	float clip_dist = dot(clip_plane.xyz, position) + clip_plane.w;
	if ((clip_dist < 0.0) || ((clip_slab > 0.0) && (clip_dist > clip_slab)))
	{
		// move the point outside of the view volume so that it is culled
		gl_PointSize = 0.0;
		gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
		return;
	}

    vec4 mv_pos = modelview_matrix * vec4(position, 1.0);
    vec4 proj = projection_matrix * vec4(radius, 0.0, mv_pos.z, mv_pos.w);
    gl_PointSize = viewport_width * proj.x / proj.w;

	Out.mv_pos = mv_pos.xyz;
	Out.scalar_field = length(vector_field);
    gl_Position = projection_matrix * mv_pos;  
}
