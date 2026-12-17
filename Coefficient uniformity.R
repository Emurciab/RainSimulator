###Installing packages####

install.packages("readxl")
install.packages("ggplot")
install.packages("reshape2")
install.packages("dplyr")
library(readxl)
library("ggplot2")
library(reshape2)
library(dplyr)
###Reading file####
setwd("U:/Rain Simulator")
excel_file <- "Uniformity test.xlsx"
folder_file <- "U:/Rain simulator/"
excel_file <- paste(folder_file, excel_file, sep = "")
excel_file <- read_excel(excel_file)
data_frame_file <- as.data.frame(excel_file)

####Filtering by intensity######
low_intensity <- data_frame_file %>%
  filter(Nozzle == "Low")
Mean_low_intensity <- mean(low_intensity$Weigth)


Medium_intensity <- data_frame_file %>%
  filter(Nozzle == "Medium")

Medium_intensity<- Medium_intensity[complete.cases(Medium_intensity),] 
Mean_medium_intensity <- mean(Medium_intensity$Weigth)


High_intensity <- data_frame_file %>%
  filter(Nozzle == "High")


High_intensity<- High_intensity[complete.cases(High_intensity),] 
Mean_High_intensity <- mean(High_intensity$Weigth)
#### Coefficient Uniformity####

for (i in 1:length(low_intensity$Weigth)){
  low_intensity[i,7] <- abs(low_intensity[i,2] - Mean_low_intensity)
}
names(low_intensity)[7] <- "d"
average_dif_low <- mean(low_intensity$d)
CU_low <- 100*(1-(average_dif_low/Mean_low_intensity))

for (i in 1:length(Medium_intensity$Weigth)){
  Medium_intensity[i,7] <- abs(Medium_intensity[i,2] - Mean_medium_intensity)
}
names(Medium_intensity)[7] <- "d"
average_dif_Medium <- mean(Medium_intensity$d)
CU_Medium <- 100*(1-(average_dif_Medium/Mean_medium_intensity))

for (i in 1:length(High_intensity$Weigth)){
  High_intensity[i,7] <- abs(High_intensity[i,2] - Mean_High_intensity)
}
names(High_intensity)[7] <- "d"
average_dif_High <- mean(High_intensity$d)
CU_High <- 100*(1-(average_dif_High/Mean_High_intensity))



low_intensity_plot_CU <- ggplot(low_intensity, aes(x= X_cordinate, y = Y_cordinate)) + 
  geom_raster((aes(fill = Weigth))) +
  scale_fill_gradient(low = "lightblue", high = "darkblue")+
  labs(title = "Coefficient Uniformity low intensity", x = "X (cm)", y = "Y (cm)")


Medium_intensity_plot_CU <- ggplot(Medium_intensity, aes(x= X_cordinate, y = Y_cordinate)) + 
  geom_raster((aes(fill = Weigth))) +
  scale_fill_gradient(low = "lightblue", high = "darkblue")+
  labs(title = "Coefficient Uniformity medium intensity", x = "X (cm)", y = "Y (cm)")

High_intensity_plot_CU <- ggplot(High_intensity, aes(x= X_cordinate, y = Y_cordinate)) + 
  geom_raster((aes(fill = Weigth))) +
  scale_fill_gradient(low = "lightblue", high = "darkblue")+
  labs(title = "Coefficient Uniformity High intensity", x = "X (cm)", y = "Y (cm)")
