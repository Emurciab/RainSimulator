###Installing packages####

install.packages("readxl")
install.packages("ggplot")
install.packages("reshape2")
install.packages("dplyr")
library(readxl)
library("ggplot2")
library(reshape2)
library(dplyr)
library(gghalves)
library(patchwork)
###Reading file####
setwd("U:/Rain Simulator")
excel_file_drop <- "Drop_test.xlsx"
folder_file_drop <- "U:/Rain simulator/"
excel_file_drop <- paste(folder_file_drop, excel_file_drop, sep = "")
excel_file_drop <- read_excel(excel_file_drop, 1, col_names = T)
data_frame_file_drop <- as.data.frame(excel_file_drop)

####Filtering by intensity######

Big_drop <- data_frame_file_drop %>%
  filter(Type == "Big") 


Medium_drop <- data_frame_file_drop %>%
  filter(Type == "Medium") %>%
  group_by(Trial)

Fine_drop <- data_frame_file_drop %>%
  filter(Type == "Fine") %>%
  group_by(Trial)

###ggplots####

Big_plot <- ggplot(Big_drop,
         aes(y = mm,
             x = Trial,
             color = Trial)) +
  scale_y_continuous(breaks = seq(0, 6, 0.5), limits = c(0,6))+
  geom_half_boxplot(side = "l", width = 0.8, alpha = 0.3, nudge = 0.1) +
  geom_half_point(side = "l", size = 0.3) + 
  geom_half_violin(aes(fill =  Trial), side = "r")+
  guides(fill = F, color = F) +
  coord_flip()
Big_plot  


Medium_plot <- ggplot(Medium_drop,
                   aes(y = mm,
                       x = Trial,
                       color = Trial)) +
  scale_y_continuous(breaks = seq(0, 6, 0.5), limits = c(0,6))+
  geom_half_boxplot(side = "l", width = 0.8, alpha = 0.3, nudge = 0.1) +
  geom_half_point(side = "l", size = 0.3) + 
  geom_half_violin(aes(fill =  Trial), side = "r")+
  guides(fill = F, color = F) +
  coord_flip()
Medium_plot  

Fine_plot <- ggplot(Fine_drop,
                      aes(y = mm,
                          x = Trial,
                          color = Trial)) +
  scale_y_continuous(breaks = seq(0, 6, 0.5), limits = c(0,6))+
  geom_half_boxplot(side = "l", width = 0.8, alpha = 0.3, nudge = 0.1) +
  geom_half_point(side = "l", size = 0.3) + 
  geom_half_violin(aes(fill =  Trial), side = "r")+
  guides(fill = F, color = F) +
  coord_flip()
Fine_plot  

(Big_plot / Medium_plot / Fine_plot ) +
  plot_annotation(title = "Drop size distribution",
                  caption = "Intensity ",
                  tag_levels = "1",
                  tag_prefix = "Intensity",
                  theme = theme(plot.title = element_text(size = 18,
                                        color = "blue",
                                        hjust = 0.5)
))
