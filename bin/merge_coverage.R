#!/usr/bin/env Rscript
# chrM's mean and median coverage from CollectWgsMetrics, and the two per-base coverage tracks merged into one in
# chrM coordinates: the shifted control region's positions shifted back. cpg-flow-mito's extract_coverage_mean and
# merge_coverage, unchanged but for taking the paths as arguments:
#   merge_coverage.R <metrics> <non control region> <shifted control region> <mean out> <median out> <merged out>
args = commandArgs(trailingOnly=TRUE)

df = read.table(
    args[1],skip=6,header=TRUE,stringsAsFactors=FALSE,sep='\t',nrows=1
)
write.table(
    floor(df[,"MEAN_COVERAGE"]),
    args[4],
    quote=F, col.names=F, row.names=F)
write.table(
    df[,"MEDIAN_COVERAGE"],
    args[5],
    quote=F, col.names=F, row.names=F)

shift_back = function(x) {
    if (x < 8570) {
        return(x + 8000)
    } else {
        return (x - 8569)
    }
}

control_region_shifted = read.table(args[3], header=T)
shifted_back = sapply(control_region_shifted[,"pos"], shift_back)
control_region_shifted[,"pos"] = shifted_back

beginning = subset(control_region_shifted, control_region_shifted[,'pos']<8000)
end = subset(control_region_shifted, control_region_shifted[,'pos']>8000)

non_control_region = read.table(args[2], header=T)
combined_table = rbind(beginning, non_control_region, end)
write.table(combined_table, args[6], row.names=F, col.names=T, quote=F, sep="\t")
