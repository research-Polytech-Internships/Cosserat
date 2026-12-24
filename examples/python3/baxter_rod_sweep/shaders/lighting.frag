#version 120
// One directional light with shadows, for OglShadowShader.
//
// The shadow map of SOFA holds 1.02 sqrt(d^2 + 1), d being the distance to the origin of the light frame, whereas its
// own lighting shaders compare it with the depth along the light: almost no shadow is cast. The same quantity is
// compared here; along a ray it is ordered like the depth.

uniform sampler2D u_shadowTextures[MAX_NUMBER_OF_LIGHTS];
uniform float u_zFars[MAX_NUMBER_OF_LIGHTS];
uniform float u_zNears[MAX_NUMBER_OF_LIGHTS];

varying vec3 normal, toLight, toEye;

const float SPECULAR = 0.25, SHININESS = 60.0;

#if ENABLE_SHADOW == 1
varying vec3 lightSpacePosition, shadowMapPosition;

const float BIAS = 0.017;                                  // [m], above the step of the 8-bit map (zFar / 255)
const float TEXEL = 1.0 / 4096.0;                          // shadowTextureSize of the light

float lit()
{
    vec2 uv = shadowMapPosition.xy;
    float range = u_zFars[0] - u_zNears[0];
    float here = (length(vec4(lightSpacePosition, 1.0)) - BIAS - u_zNears[0]) / range;
    if (here > 0.95 || any(lessThan(uv, vec2(0.0))) || any(greaterThan(uv, vec2(1.0))))
        return 1.0;                                        // out of the shadow map
    float sum = 0.0;
    for (int i = -1; i <= 1; ++i)
        for (int j = -1; j <= 1; ++j)
            sum += float(here <= texture2D(u_shadowTextures[0], uv + TEXEL * vec2(i, j)).x / 1.02);
    return sum / 9.0;
}
#endif

void main()
{
    vec3 n = normalize(normal), l = normalize(toLight);
    float direct = max(dot(n, l), 0.0);
#if ENABLE_SHADOW == 1
    if (direct > 0.0)
        direct *= lit();
#endif
    vec3 color = (gl_LightModel.ambient * gl_FrontMaterial.ambient).rgb
               + direct * (gl_FrontMaterial.diffuse * gl_LightSource[0].diffuse).rgb;
    if (direct > 0.0)
        color += SPECULAR * direct * pow(max(dot(n, normalize(l + normalize(toEye))), 0.0), SHININESS);
    gl_FragColor = vec4(color, gl_FrontMaterial.diffuse.a);
}
