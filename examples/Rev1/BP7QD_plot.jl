using HighSeas
using CairoMakie
using CSV
using CUDA
using Peaks

input_dict = readSheet("../GPU_CUDA/BP7input.txt")





sample_point = 1
samplers = loadData("../GPU_CUDA/BP7QD_out/2026_09_28T18_21_55.307/CUDA/saved_SamplerSaver.jld2")

d_vector = CSV.File("../resources/scec/bp7/bp7-qd-a/highseas.8/BP7_output/fltst_strk+000dp+000.dat";header=7, skipto=8)


data = samplers.samplers[sample_point]


sampfig = Figure(size=(1920,1080))
sampax = Axis(sampfig[1,1], title="Sample point 1 comparison (x:0.0, y:0.0)", xlabel="Time [yr]", ylabel="log10(V₂)")


lines!(sampax, data.times/(365*24*60*60), log10.(data.Vs), label="highseas", color=:black, linewidth=7)
lines!(sampax, d_vector.t/(365*24*60*60), d_vector.slip_rate_2, label="highseas vector", color=:green, linewidth=7, linestyle=:dash)
sampax.titlesize=40
sampax.xlabelsize = 40
sampax.ylabelsize = 40
sampax.xticklabelsize = 40
sampax.yticklabelsize = 40
axislegend(sampax, labelsize=40)

save("sliprate_plot.pdf", sampfig, backend=CairoMakie)
