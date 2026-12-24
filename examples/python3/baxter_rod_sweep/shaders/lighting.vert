#version 120
// One directional light with shadows. See lighting.frag.

uniform vec3 u_lightDirs[MAX_NUMBER_OF_LIGHTS];
uniform mat4 u_lightProjectionMatrices[MAX_NUMBER_OF_LIGHTS];
uniform mat4 u_lightModelViewMatrices[MAX_NUMBER_OF_LIGHTS];

varying vec3 normal, toLight, toEye;
#if ENABLE_SHADOW == 1
varying vec3 lightSpacePosition, shadowMapPosition;
#endif

void main()
{
#if ENABLE_SHADOW == 1
    // xyz only: SOFA leaves the last row of this matrix uninitialised, see panel_view.py.
    mat4 m = u_lightModelViewMatrices[0];
    lightSpacePosition = m[0].xyz * gl_Vertex.x + m[1].xyz * gl_Vertex.y + m[2].xyz * gl_Vertex.z + m[3].xyz;
    shadowMapPosition = 0.5 * (u_lightProjectionMatrices[0] * vec4(lightSpacePosition, 1.0)).xyz + 0.5;
#endif
    normal = gl_NormalMatrix * gl_Normal;
    toLight = -(gl_ModelViewMatrix * vec4(u_lightDirs[0], 0.0)).xyz;
    toEye = -(gl_ModelViewMatrix * gl_Vertex).xyz;
    gl_Position = ftransform();
}
