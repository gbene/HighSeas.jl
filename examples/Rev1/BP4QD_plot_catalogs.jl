using HighSeas
using CairoMakie
using CSV
using CUDA
using Format

input_dict = readSheet("../GPU_CUDA/BP4input.txt")




catalog_500 = loadData("BP4QD_out/2026_10_02T16_59_06.282/CUDA/saved_CatalogSaver.jld2")
catalog_250 = loadData("BP4QD_out/2026_10_02T16_23_25.304/CUDA/saved_CatalogSaver.jld2")
catalog_125 = loadData("BP4QD_out/2026_10_02T16_19_32.508/CUDA/saved_CatalogSaver.jld2")


linesize=6
markersize=20
fontsize = 40
legendsize=40
catalogfig, catalogax = HighSeas.plotCatalog(catalog_500, "mag";ax_kwargs=(ylabel="Magnitude",), stem_kwargs=(color=:blue, label="500 x 500 m", stemcolor=:blue, trunkwidth=0, stemwidth=linesize, markersize=markersize))
HighSeas.plotCatalog(catalog_250, "mag", catalogax; stem_kwargs=(color=:red, label="250 x 250 m", stemcolor=:red, trunkwidth=0, stemwidth=linesize, markersize=markersize))
HighSeas.plotCatalog(catalog_125, "mag", catalogax; stem_kwargs=(color=:green, label="125 x 125 m", stemcolor=:green, trunkwidth=0, stemwidth=linesize, markersize=markersize))

catalogax.titlesize = fontsize
catalogax.xlabelsize = fontsize
catalogax.ylabelsize = fontsize
catalogax.xticklabelsize = fontsize
catalogax.yticklabelsize = fontsize

axislegend(catalogax,position = :rb, labelsize=legendsize)

save("catalog_comparison.pdf", catalogfig, backend=CairoMakie)
