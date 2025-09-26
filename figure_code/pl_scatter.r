pl_scatter <- function (mr_results, dat) 
{
  mrres <- plyr::dlply(dat, c("id.exposure", "id.outcome"), 
                       function(d) {
                         d <- plyr::mutate(d)
                         if (nrow(d) < 2 | sum(d$mr_keep) == 0) {
                           return(blank_plot("Insufficient number of SNPs"))
                         }
                         d <- subset(d, mr_keep)
                         index <- d$beta.exposure < 0
                         d$beta.exposure[index] <- d$beta.exposure[index] * 
                           -1
                         d$beta.outcome[index] <- d$beta.outcome[index] * 
                           -1
                         mrres <- subset(mr_results, id.exposure == d$id.exposure[1] & 
                                           id.outcome == d$id.outcome[1])
                         mrres$a <- 0
                         if ("MR Egger" %in% mrres$method) {
                           temp <- mr_egger_regression(d$beta.exposure, 
                                                       d$beta.outcome, d$se.exposure, d$se.outcome, 
                                                       default_parameters())
                           mrres$a[mrres$method == "MR Egger"] <- temp$b_i
                         }
                         if ("MR Egger (bootstrap)" %in% mrres$method) {
                           temp <- mr_egger_regression_bootstrap(d$beta.exposure, 
                                                                 d$beta.outcome, d$se.exposure, d$se.outcome, 
                                                                 default_parameters())
                           mrres$a[mrres$method == "MR Egger (bootstrap)"] <- temp$b_i
                         }
                         ggplot2::ggplot(data = d, ggplot2::aes(x = beta.exposure, 
                                                                y = beta.outcome)) + ggplot2::geom_errorbar(ggplot2::aes(ymin = beta.outcome - 
                                                                                                                           se.outcome, ymax = beta.outcome + se.outcome), 
                                                                                                            colour = "grey", width = 0 ,size = 0.5) + ggplot2::geom_errorbarh(ggplot2::aes(xmin = beta.exposure - 
                                                                                                                                                                                             se.exposure, xmax = beta.exposure + se.exposure), 
                                                                                                                                                                              colour = "grey", height = 0 ,size = 0.5) + ggplot2::geom_point(colour = "darkred" , size = 1.8) + 
                           ggplot2::geom_abline(data = mrres, ggplot2::aes(intercept = a, 
                                                                           slope = b, colour = method) , show.legend = TRUE ,size = 0.6) + 
                           ggplot2::scale_colour_manual(values = c("#e31a1c", 
                                                                   "#1f78b4",  "#33a02c", "#fb9a99", 
                                                                   "#fdbf6f", "#ff7f00", "#cab2d6", 
                                                                   "#6a3d9a", "#ffff99", "#b15928","#a6cee3","#b2df8a")) + 
                           ggplot2::labs(colour = "MR Test", 
                                         x = paste("SNP effect on", d$exposure[1]), 
                                         y = paste("SNP effect on", d$outcome[1])) + 
                           ggplot2::theme_bw()+ 
                           ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2))+
                           ggplot2::theme(legend.position = "top", 
                                          legend.direction = "vertical",
                                          panel.border = element_rect(colour = "black", fill = NA, size = 0.5),
                                          panel.background = element_blank(),
                                          plot.background = element_blank(),
                                          axis.title = element_text(face = "bold", color = "black", size = 10),
                                          axis.text = element_text(color = "black", size = 9, face = "bold"),
                                          legend.background = element_blank(),
                                          legend.title = element_text(face = "bold", color = "black", size = 12 ,hjust = 0.5),
                                          legend.text = element_text(face = "bold", color = "black", size = 9))
                         
                       })
  mrres
}