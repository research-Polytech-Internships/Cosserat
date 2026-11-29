# -*- coding: utf-8 -*-
"""
    Cosserat class in SofaPython3.
"""

__authors__ = "younesssss"
__contact__ = "adagolodjo@protonmail.com"
__version__ = "1.0.0"
__copyright__ = "(c) 2021,Inria"
__date__ = "October, 26 2021"

import Sofa
from cosserat.usefulFunctions import buildEdges, pluginList, BuildCosseratGeometry

linearConfig = {'init_pos': [0., 0., 0.], 'tot_length': 1, 'nbSectionS': 15,
                'nbFramesF': 30, 'buildCollisionModel': 1, 'beamMass': 0.22}

nonLinearConfig = {'init_pos': [0., 0., 0.], 'tot_length': 1, 'nbSectionS': 8,
                   'nbFramesF': 12, 'buildCollisionModel': 1, 'beamMass': 0.22}


def addEdgeCollision(parentNode, position3D, edges):
    collisInstrumentCombined = parentNode.addChild('collisInstrumentCombined')
    collisInstrumentCombined.addObject('EdgeSetTopologyContainer', name="collisEdgeSet", position=position3D,
                                       edges=edges)
    collisInstrumentCombined.addObject('EdgeSetTopologyModifier', name="collisEdgeModifier")
    collisInstrumentCombined.addObject('MechanicalObject', name="CollisionDOFs")
    collisInstrumentCombined.addObject('LineCollisionModel', bothSide="1", group='2')
    collisInstrumentCombined.addObject('PointCollisionModel', bothSide="1", group='2')
    collisInstrumentCombined.addObject('IdentityMapping', name="mapping")
    return collisInstrumentCombined


def hasIntegrationScheme(node):
    """True if the node, or one of its ancestors, has an integration scheme (category 'OdeSolver' before SOFA 26.12).

    The test cannot rely on the object name: it depends on the class name, not on the alias used to create it.
    """
    schemes = {'IntegrationScheme', 'OdeSolver'}
    # some bindings (e.g. topology modifiers) have no getCategories
    if any(schemes & set(getattr(obj, 'getCategories', list)()) for obj in node.objects):
        return True
    return any(hasIntegrationScheme(parent) for parent in node.parents)


def legendreAbscissae(curv_abs_sections):
    """curvAbscissa of LegendrePolynomialsMapping for sections delimited by the given curvilinear abscissae.

    Section [a, b] of a rod of length L starting at s0 is evaluated at its middle, t = (a + b - 2 s0) / L - 1, in the
    interval [-1, 1] where the Legendre polynomials are orthogonal. The mapping does not use the first value.
    """
    base, tip = curv_abs_sections[0], curv_abs_sections[-1]
    middles = [(a + b - 2 * base) / (tip - base) - 1
               for a, b in zip(curv_abs_sections[:-1], curv_abs_sections[1:])]
    return [-1.0] + middles


class NonLinearCosserat(Sofa.Prefab):
    """Cosserat rod whose strains (torsion, bending around y and z) are given by Legendre polynomials.

    The unknowns are the control points c_j: one Vec3 per polynomial. The strain of a section is the value of the
    series  sum_j c_j P_j(2 s / L - 1)  at the middle of the section, constant inside the section.

    Parameters (keyword arguments):
        parent (Sofa.Node):            node of the rod; a solver node is added if neither it nor an ancestor has an
                                        integration scheme
        cosseratGeometry (dict):       init_pos, tot_length, nbSectionS, nbFramesF, beamMass
        legendreControlPoints (list):  initial (and rest) control points, at most 'order' of them
        order (int):                   number of Legendre polynomials; no more than the number of sections
        useCollisionModel (bool):      add an edge collision model on the frames
        inertialParams (dict):         optional GI, GA, EI, EA, used instead of youngModulus / poissonRatio

    Structure, below the solver node:
        rigidBase                       Rigid3d base of the rod
        └── cosseratInSofaFrameNode     Rigid3d frames, Strain2FramesCosseratMapping (also a child of
                                        cosseratCoordinate); with a mass: UniformMass and CosseratBiasForceField
        legendreControlPointsNode       Vec3d control points
        └── cosseratCoordinate          Vec3d section strains, LegendrePolynomialsMapping, BeamHookeLawForceField

    Strain2FramesCosseratMapping needs a direct solver such as SparseLDLSolver (not the BTD solver).
    """
    prefabParameters = [
        {'name': 'position', 'type': 'Rigid3d::VecCoord', 'help': 'Cosserat base position',
         'default': [[0., 0., 0., 0, 0, 0, 1.]]},
        {'name': 'translation', 'type': 'Vec3d', 'help': 'Cosserat base translation', 'default': [0., 0., 0.]},
        {'name': 'rotation', 'type': 'Vec3d', 'help': 'Cosserat base rotation', 'default': [0., 0., 0.]},
        {'name': 'youngModulus', 'type': 'double', 'help': 'Beam Young modulus', 'default': 1.e6},
        {'name': 'poissonRatio', 'type': 'double', 'help': 'Beam poisson ratio', 'default': 0.4},
        {'name': 'shape', 'type': 'string', 'help': 'beam section', 'default': "circular"},
        {'name': 'radius', 'type': 'double', 'help': 'the radius in case of circular section', 'default': 1.0},
        {'name': 'length_Y', 'type': 'double', 'help': 'side along y of a rectangular section', 'default': 1.0},
        {'name': 'length_Z', 'type': 'double', 'help': 'side along z of a rectangular section', 'default': 1.0},
        {'name': 'rayleighStiffness', 'type': 'double', 'help': 'Rayleigh damping - stiffness matrix coefficient',
         'default': 0.0},
        {'name': 'attachingToLink', 'type': 'string', 'help': 'a rest shape force field will constraint the object '
                                                              'to follow arm position', 'default': '1'},
        {'name': 'showObject', 'type': 'string', 'help': ' Draw object arrow ', 'default': '0'}]

    def __init__(self, *args, **kwargs):
        Sofa.Prefab.__init__(self, *args, **kwargs)
        self.cosseratGeometry = kwargs['cosseratGeometry']
        self.needCollisionModel = kwargs['useCollisionModel']
        self.beamMass = self.cosseratGeometry['beamMass']
        self.parent = kwargs['parent']
        self.legendreControlPos = kwargs['legendreControlPoints']
        self.polynomOrder = kwargs['order']
        self.useInertiaParams = False
        if hasIntegrationScheme(self.parent):
            self.solverNode = self.parent
        else:
            self.solverNode = self.addSolverNode()
        if 'inertialParams' in kwargs:
            self.useInertiaParams = True
            self.inertialParams = kwargs['inertialParams']

        self.rigidBaseNode = self.addRigidBaseNode()
        [_, curv_abs_inputS, sectionLength, framesF, curv_abs_outputF, frames3D] = \
            BuildCosseratGeometry(self.cosseratGeometry)
        self.legendreControlPointsNode = self.addLegendrePolynomialsNode()
        self.cosseratCoordinateNode = self.addCosseratCoordinate(sectionLength, curv_abs_inputS)
        self.cosseratFrame = self.addCosseratFrame(framesF, curv_abs_inputS, curv_abs_outputF)
        if self.needCollisionModel:
            tab_edges = buildEdges(frames3D)
            self.cosseratFrameCollision = addEdgeCollision(self.cosseratFrame, frames3D, tab_edges)

    def init(self):
        pass

    def addSolverNode(self):
        solverNode = self.addChild('solverNode')
        solverNode.addObject('EulerImplicitIntegrationScheme', rayleighStiffness="0.2", rayleighMass='0.1')
        solverNode.addObject('SparseLDLSolver', name='solver', template="CompressedRowSparseMatrixd")
        solverNode.addObject('GenericConstraintCorrection')
        return solverNode

    def addRigidBaseNode(self):
        rigidBaseNode = self.solverNode.addChild('rigidBase')

        trans = [t for t in self.translation.value]
        rot = [r for r in self.rotation.value]
        positions = []
        for pos in self.position.value:
            _pos = [p for p in pos]
            positions.append(_pos)
        rigidBaseNode.addObject('MechanicalObject', template='Rigid3d', name="RigidBaseMO",
                                showObjectScale=0.2, translation=trans,
                                position=positions, rotation=rot, showObject=int(self.showObject.value))
        # one can choose to set this to false and directly attach the beam base
        # to a control object in order to be able to drive it.
        if int(self.attachingToLink.value):
            rigidBaseNode.addObject('RestShapeSpringsForceField', name='spring',
                                    stiffness=1e14, angularStiffness=1.e14, external_points=0,
                                    mstate="@RigidBaseMO", points=0, template="Rigid3d")
        return rigidBaseNode

    def addLegendrePolynomialsNode(self):
        legendreControlPointsNode = self.solverNode.addChild('legendreControlPointsNode')
        # legendreControlPointsNode.addObject('EulerImplicitSolver', rayleighStiffness="0.2", rayleighMass='0.1')
        # legendreControlPointsNode.addObject('CGLinearSolver', tolerance=1.e-12, iterations=1, threshold=1.e-18)
        legendreControlPointsNode.addObject('MechanicalObject',
                                            template='Vec3d', name='legendreControlPointsMO',
                                            position=self.legendreControlPos, rest_position=self.legendreControlPos,
                                            showIndices=0)
        return legendreControlPointsNode

    def addCosseratCoordinate(self, longeurS, curv_abs_inputS):
        cosseratCoordinateNode = self.legendreControlPointsNode.addChild('cosseratCoordinate')
        positionXi = [[0., 0., 0.] for _ in range(len(curv_abs_inputS) - 1)]
        cosseratCoordinateNode.addObject('MechanicalObject',
                                         template='Vec3d', name='cosseratCoordinateMO', position=positionXi,
                                         showIndices=0)
        if self.useInertiaParams is False:
            cosseratCoordinateNode.addObject('BeamHookeLawForceField', crossSectionShape=self.shape.value,
                                             length=longeurS, radius=self.radius.value,
                                             youngModulus=self.youngModulus.value, poissonRatio=self.poissonRatio.value,
                                             rayleighStiffness=self.rayleighStiffness.value,
                                             lengthY=self.length_Y.value, lengthZ=self.length_Z.value)
        else:
            GA = self.inertialParams['GA']
            GI = self.inertialParams['GI']
            EA = self.inertialParams['EA']
            EI = self.inertialParams['EI']
            cosseratCoordinateNode.addObject('BeamHookeLawForceField', crossSectionShape=self.shape.value,
                                             length=longeurS, radius=self.radius.value, useInertiaParams=True,
                                             GI=GI, GA=GA, EI=EI, EA=EA, rayleighStiffness=self.rayleighStiffness.value,
                                             lengthY=self.length_Y.value, lengthZ=self.length_Z.value)
        cosseratCoordinateNode.addObject('LegendrePolynomialsMapping',
                                         curvAbscissa=legendreAbscissae(curv_abs_inputS), order=self.polynomOrder,
                                         applyRestPosition=True)
        return cosseratCoordinateNode

    def addCosseratFrame(self, framesF, curv_abs_inputS, curv_abs_outputF):

        cosseratInSofaFrameNode = self.rigidBaseNode.addChild('cosseratInSofaFrameNode')
        self.cosseratCoordinateNode.addChild(cosseratInSofaFrameNode)
        framesMO = cosseratInSofaFrameNode.addObject('MechanicalObject', template='Rigid3d',
                                                     name="FramesMO", position=framesF,
                                                     showObject=int(self.showObject.value), showObjectScale=0.05)
        cosseratInSofaFrameNode.addObject('Strain2FramesCosseratMapping', curv_abs_input=curv_abs_inputS,
                                          curv_abs_output=curv_abs_outputF, name='cosseratMapping',
                                          input1=self.cosseratCoordinateNode.cosseratCoordinateMO.getLinkPath(),
                                          input2=self.rigidBaseNode.RigidBaseMO.getLinkPath(),
                                          output=framesMO.getLinkPath(), debug=0, radius=self.radius.value)
        # Without mass the rod is quasi-static and there is no inertial force at all.
        if self.beamMass != 0.:
            cosseratInSofaFrameNode.addObject('UniformMass', totalMass=self.beamMass, showAxisSizeFactor='0')
            # Velocity-dependent part of the frame accelerations, -M (Jdot qdot): SOFA does not provide it
            cosseratInSofaFrameNode.addObject('CosseratBiasForceField', name='biasForceField')
        return cosseratInSofaFrameNode


initialStrain = [[0., 0., 0], [0., 0., 0], [0., 0., 0]]


def createScene(rootNode):
    rootNode.addObject('RequiredPlugin', name='plugins', pluginName=pluginList)
    rootNode.addObject('VisualStyle', displayFlags='showVisualModels showBehaviorModels hideCollisionModels '
                                                   'hideBoundingCollisionModels hideForceFields '
                                                   'hideInteractionForceFields hideWireframe')
    rootNode.findData('dt').value = 0.01
    # rootNode.findData('gravity').value = [0., -9.81, 0.]
    rootNode.findData('gravity').value = [0., 0., 0.]
    rootNode.addObject('BackgroundSetting', color='0 0.168627 0.211765')
    # rootNode.addObject('FreeMotionAnimationLoop')
    # rootNode.addObject('BlockGaussSeidelConstraintSolver', tolerance=1e-5, maxIterations=5e2)
    rootNode.addObject('Camera', position="-35 0 280", lookAt="0 0 0")
    rootNode.addObject('DefaultAnimationLoop')

    solverNode = rootNode.addChild('solverNode')
    solverNode.addObject('EulerImplicitIntegrationScheme', rayleighStiffness="0.2", rayleighMass='0.1')
    solverNode.addObject('SparseLDLSolver', name='solver', template="CompressedRowSparseMatrixd")
    # solverNode.addObject('SparseLUSolver', name='solver', template="CompressedRowSparseMatrixd")
    # solverNode.addObject('CGLinearSolver', tolerance=1.e-12, iterations=1000, threshold=1.e-18)

    needCollisionModel = 0  # use this if the collision model if the beam will interact with another object
    # the prefab adds itself to its parent
    nonLinearCosserat = NonLinearCosserat(parent=solverNode, cosseratGeometry=nonLinearConfig,
                                          useCollisionModel=needCollisionModel, name="cosserat", radius=0.1,
                                          legendreControlPoints=initialStrain, order=3)

    beamFrame = nonLinearCosserat.cosseratFrame
    beamFrame.addObject('ConstantForceField', name='constForce', showArrowSize=1.e-8, indices=12,
                        forces=[[0., 0., 0., 0., 0., 450.]])

    return rootNode
