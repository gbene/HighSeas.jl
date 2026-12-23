using HighSeas
using CUDA # Change this to AMDGPU, METAL and so on to use those backends. METAL does not support Float64 so for now it is not supported
using JLD2
using GLMakie
using BenchmarkTools


set_GPUbackend() # To use UnifiedMemory add "unified" as the method argument. Default is DeviceMemory. AMDGPU ony supports DeviceMemory
input_dict = readSheet("BP7input.txt")

# Define the domain

grid = PowerGrid(input_dict)
fault = RectangleFault(input_dict, grid)

patch = HighSeas.CircularPatch(input_dict, grid)

domain = Domain(grid, fault, patch)

# Define the material

material = SimpleMaterial(input_dict)






# Define the experiment

experiment = HighSeas.BP7QDExp(input_dict, material, domain, 100, "BP7QD_AL_out")

# Define the error law and stepper

# errorlaw = DoubleError(experiment)
errorlaw = HighSeas.VectorDoubleError(experiment)
stepper  = AdaptiveStepper(input_dict, errorlaw)
# stepper  = AdaptiveStepper(input_dict, errorlaw, saved_step)

# Define the Govenring equations

underlyingstresslaw = StressFFT(experiment)

stresslaw = HighSeas.StressBP7(experiment, underlyingstresslaw, stepper)
statelaw = AgeingLaw(experiment)

explicitlaw = ExplicitRate(experiment)
linearlaw = LinearizedRate(experiment)
hybridlaw = HybridRate(0.00001, explicitlaw, linearlaw)

governing_equations = GoverningEquations(hybridlaw, stresslaw, statelaw)






# Define the algorithm used to solve

algorithm = CustomNewtonSolver(experiment, governing_equations, stepper)

# Define the detector (i.e. what to do when V reaches a certain value)

detector = CatalogDetector(1e-3, 1e-2, experiment, algorithm)

# Additional live plotting. This works only with CUDA.UnifiedMemory

# plotter = RSPlotter(experiment, algorithm, 10)

# Additional samplers

samplers = Array{HighSeas.AbstractSampler, 1}(undef, 16)
for sp in 1:13
    samplers[sp] = PointSampler("../resources/scec/bp7/BP7_sample_points.txt", sp, 700000, experiment)
end
samplers[14] = SectionSampler("dx", 0.0, "y", 700000, experiment)
samplers[15] = SectionSampler("dx", 0.0, "x", 700000, experiment)

samplers[16] = ContourSampler("V", 1e-3, experiment)
# # # samplers = [ContourSampler(:V, 1e-3, experiment)]

# # Define savers

stepsaver = StepSaver(500, experiment, algorithm) # save simulation state at every 500 steps
catalogsaver = CatalogSaver(500, experiment, algorithm) # save catalog at every 500 steps

# # # snapshotsaver = SnaptshotSaver("BP4QD_out", 100, plotter, experiment, algorithm) # save a figure at every 500 steps
samplersaver = SamplerSaver(500, samplers, experiment, algorithm) # save the samplers at every 500 steps


# savers = [stepsaver, catalogsaver]
# or
# savers = [stepsaver, catalogsaver, snapshotsaver]
#or
savers = [stepsaver, catalogsaver, samplersaver]
#or ...




# Define the solver (i.e. use definite steps or time?)
tf = input_dict["tf"]*(365*24*60*60)

# solver = StepSolver(1, savers, detector)

# solver = TimeSolver(tf, savers, detector)

# or add samplers
solver = TimeSolver(tf, savers, detector, samplers)

notifier = MailNotifier("protonmail_user", "protonmail_token", "smtp://smtp.protonmail.ch:587")


# Solve
# HighSeas.solve(experiment, algorithm, solver)
HighSeas.solve(experiment, algorithm, solver, notifier)

# HighSeas.solve(experiment, algorithm, solver, plotter)
