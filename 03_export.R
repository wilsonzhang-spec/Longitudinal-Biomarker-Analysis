# Export aggregate summaries only; never export participant-level records.
dir.create("outputs", showWarnings=FALSE)
write_table <- function(x, name) {
  if (is.data.frame(x)) write.csv(x, file.path("outputs", paste0(name,".csv")), row.names=FALSE)
}
for (nm in c("dictionary","sample_flow","marker_summary","day_coverage","value_heaping","pair_equality","missing_patterns","pattern_key","patient_description","baseline_description","baseline_availability","baseline_correlations","daily_description","change_description","model_status","model_screening","model_coefficients","model_predictions")) write_table(EDA6$tables[[nm]],paste0("eda_",nm))
for (nm in c("baseline_summary","coverage","missing_summary","range_review","validation_summary","fit_summary","fit_status","change_table","chain_contrasts","random_effects","observed_contrasts","delta_table")) if(exists(nm,inherits=FALSE)) write_table(get(nm),nm)
for (nm in names(pooled_coefficients)) write_table(pooled_coefficients[[nm]],paste0("pooled_",nm))
for (nm in names(global_tests)) writeLines(capture.output(print(global_tests[[nm]])),file.path("outputs",paste0("D1_",nm,".txt")))
for (nm in names(trajectory_results)) {
  z <- trajectory_results[[nm]]
  write_table(z,paste0("trajectory_",nm))
  p <- ggplot2::ggplot(z,ggplot2::aes(Day,Ratio_or_GM,colour=factor(Group),fill=factor(Group)))+ggplot2::geom_ribbon(ggplot2::aes(ymin=Lower,ymax=Upper),alpha=.15,colour=NA)+ggplot2::geom_line()+ggplot2::labs(y="Geometric mean at age 60",colour="Group",fill="Group")+ggplot2::theme_bw()
  ggplot2::ggsave(file.path("outputs",paste0("trajectory_",nm,".png")),p,width=8,height=5)
}
for (nm in names(EDA6$plots)) if(grepl("^(missing$|coverage$|baseline_correlation$|observed_trajectory|model_trajectory)",nm)) ggplot2::ggsave(file.path("outputs",paste0(nm,".png")),EDA6$plots[[nm]],width=12,height=8)
writeLines(capture.output(sessionInfo()),"outputs/session_info.txt")
