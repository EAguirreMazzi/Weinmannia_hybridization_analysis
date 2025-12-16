rm(list=objects())
graphics.off()
library(raster)
library(sp)
library(rgdal)
library(viridis)
library(ape)
#load db and color pallete
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
#set file system

#create spatial point objects for samples in specimen phylogeny
coordinates<-data.frame(x=db$LongitudeDecimal,y=db$LatitudeDecimal)
coordinates<-SpatialPoints(coordinates)
#download and create Rasters with altitude South america
wd<-getwd()
SA.alt1 <- getData("worldclim",var="alt",res=0.5, lon=-90,lat=-50, path ="C:/Users/aedua/Documents/geographic_data/" )
SA.alt2 <- getData("worldclim",var="alt",res=0.5, lon=-55,lat=-50,path ="C:/Users/aedua/Documents/geographic_data/")
SA.alt3 <- getData("worldclim",var="alt",res=0.5, lon=-90,lat=-15,path ="C:/Users/aedua/Documents/geographic_data/")
SA.alt4 <- getData("worldclim",var="alt",res=0.5, lon=-55,lat=-15,path ="C:/Users/aedua/Documents/geographic_data/")
SA.alt5 <- getData("worldclim",var="alt",res=0.5, lon=-90,lat=1,path ="C:/Users/aedua/Documents/geographic_data/")
SA.alt6 <- getData("worldclim",var="alt",res=0.5, lon=-55,lat=1,path ="C:/Users/aedua/Documents/geographic_data/")
#Merge worldclim tiles
SA.all <- mosaic(SA.alt1, SA.alt2,SA.alt3,SA.alt4,SA.alt5,SA.alt6, fun=mean)
rm(SA.alt1);rm(SA.alt2);rm(SA.alt3);rm(SA.alt4);rm(SA.alt5);rm(SA.alt6)
#DownloadObtain political data from South America and North America
countries<-data.frame(ccodes())
countries.SA<-countries[countries$UNREGION1 %in% c("South America","Central America","Caribbean"),]
# countries.SA<-countries[countries$continent %in% c("South America","North America"),]
#political<-bind(sapply(countries.SA$ISO3,function(x){getData(country=x, "GADM", level=0,path ="C:/Users/aedua/Documents/geographic_data/")}))
#political.bol<-getData(country="BOL", "GADM", level=0)


#crop the main rasters for faster and better plotting
SA.all<- crop(SA.all, extent(-85,-30,-60,20))
#political <- crop(political, extent(-85,-30,-60,20))
#save(political, file=paste0(figures, "political_layer.Rdata"))
load(file=paste0(figures, "political_layer.Rdata"))

SA.extent<-extent(SA.all)
# Crop the raster to the defined extent
# Define the bounding box (xmin, xmax, ymin, ymax)
zoom_extent <- extent(c(range(db$LongitudeDecimal)[1]-0.5,range(db$LongitudeDecimal)[2]+0.5,range(db$LatitudeDecimal)[1]-1.27,range(db$LatitudeDecimal)[2]+3.5))
zoom1_extent <- extent(c(-71.65,-71.55, -13.2, -13.05))
zoom2_extent <- extent(c(-69.1,-68.2,-15.3,-14.0))
zoom3_extent <- extent(c(-68.2,-67.1,-17,-16))
zoom4_extent <- extent(c(-65.4,-63.7,-18.75,-17.22))


# Crop the raster to the defined extent
SA.zoom <- crop(SA.all, zoom_extent)
SA.zoom1 <- crop(SA.all, zoom1_extent)
SA.zoom2 <- crop(SA.all, zoom2_extent)
SA.zoom3 <- crop(SA.all, zoom3_extent)
SA.zoom4 <- crop(SA.all, zoom4_extent)
# crop political layers to

political.zoom <- crop(political, zoom_extent)
political1 <- crop(political.zoom, zoom1_extent)
political2 <- crop(political.zoom, zoom2_extent)
political3 <- crop(political.zoom, zoom3_extent)
political4 <- crop(political.zoom, zoom4_extent)


#define function to add scale
add_scale<- function(extent=extent){
meter_unit  <- abs(round(111.320*cos(mean(extent[3:4]))*abs(extent[1]-extent[2])/10,2))
degree_unit <- abs((extent[1]-extent[2])/10)
posXmin <-  extent[1]+(degree_unit*8)
posXmax <-  extent[2]-degree_unit
degree_unit_Y <- abs((extent[3]-extent[4])/100) #just for plotting
posY <- extent[3] + degree_unit_Y
segments(x0 = posXmin, y0 = posY, x1 = posXmax, y1 = posY, lwd = 3, col = "black")  # Scale bar line
text(x = posXmin+(degree_unit*0.25), y = posY+(2*degree_unit_Y), labels = paste0(meter_unit, " Km"), cex = 1)  # Scale label
}
#define colors, and shapes
point_colors<- group_species$color[match(db$g1,group_species$species)]
#point_colors<- adjustcolor(point_colors, alpha.f = 0.9)
#point_bg<- point_colors
#point_bg[!db$admix_category=="pure"]<-"darkgray"
point_bg <- "black"
point_pch <- ifelse(db$admix_category=="pure", 21, 3)
#define color Pallete for elevation
# col <- colorRampPalette(colors=c("darkolivegreen3", "burlywood4", "white"))
point_size <- c(0.4,0.7,0.8)
bg_lwd <- ifelse(db$admix_category=="pure", 0.2, 0.3)
col <- colorRampPalette(colors=c("#4e4e4e", "#ffffff"))
col<-col(20) 
#terrain.colors(10)
#colors<-turbo(4, alpha = 1, begin = 1, end = 0, direction = -1)
#col <- colorRampPalette(colors=c(colors,"white"))
box_col<- "blue"

svg(filename=paste0(figures, "map_inset.svg"), width = 3, height = 3)
par(mar = c(2, 2, 1, 1), oma = c(0, 0, 1, 0), mgp = c(2, 0.5, 0))
# First map

plot(political, border="black", lwd=0.3,legend=FALSE, las=1, ylab="", xlab="", 
     cex.lab=1.5, xlim=SA.extent[1:2], ylim=SA.extent[3:4],
     xaxt="n", yaxt="n", bty="n")
     box(col=box_col, lty = 1)
#plot(SA.all, asp=1, col=col, legend=FALSE, las=1, ylab="", xlab="", 
#     cex.lab=1.5, xlim=SA.extent[1:2], ylim=SA.extent[3:4],
#     xaxt="n", yaxt="n", bty="n")
#     box(col=box_col", lty = 1)
abline(h=0, lwd=1, col="black", lty=1)
#plot(political, add=TRUE, border="black", lwd=0.3)
plot(coordinates, add=TRUE, pch=point_pch, col=point_bg, bg=point_colors, lwd=bg_lwd,cex=point_size[1])
rect(zoom_extent[1], zoom_extent[3], zoom_extent[2], zoom_extent[4], border=box_col, lwd=0.5, lty = 1)
add_scale(SA.extent)
dev.off()

# Second map (zoomed region)
svg(filename=paste0(figures, "map_1.svg"), width = 8, height = 8)
par(mar = c(2, 2, 1, 1), oma = c(0, 0, 1, 0), mgp = c(2, 0.5, 0))
plot(SA.zoom, asp=1, col=col, legend=TRUE, las=1, ylab="Latitude (dec)", xlab="Longitude (dec)", 
     cex.lab=1.5, xlim=zoom_extent[1:2], ylim=zoom_extent[3:4])
plot(political.zoom, add=TRUE, border="black", lwd=0.4)
plot(coordinates, add=TRUE, pch=point_pch, col=point_bg, bg=point_colors, lwd=0.5,cex=point_size[2])
for (i in 1:4) {
    zoom_ext <- get(paste0("zoom", i, "_extent"))  # Get extent dynamically
    rect(zoom_ext[1], zoom_ext[3], zoom_ext[2], zoom_ext[4], border=box_col, lwd=0.7, lty = 1)
}    
add_scale(zoom_extent)
dev.off()



sizes <- data.frame(height=c(3,2.9,2,2,4),widths=c(3,3,3,3))
set.seed(2021)
for (i in 1:4) {
  # Open one file per panel
  svg(filename = paste0(figures, "map_inset", i, ".svg"), width = sizes$widths[i], height = sizes$height[i])  # adjust size as needed
  par(mar = c(2, 2, 1, 1), oma = c(0, 0, 0, 0), mgp = c(2, 0.5, 0))
  
  # Jitter coordinates if needed
  jitted_coordinates <- coordinates
  jitted_coordinates@coords <- jitter(
    coordinates@coords,
    factor = 1,
    amount = ifelse(i == 1, 0.01, 0.05)
  )
  
  # Load data dynamically
  zoom_obj <- get(paste0("SA.zoom", i))
  zoom_ext <- get(paste0("zoom", i, "_extent"))
  political_layer <- get(paste0("political", i))
  
  # Plot map with exact aspect and no padding
  plot(zoom_obj, asp = 1, col = col, legend = FALSE, las = 1, ylab = "", xlab = "",
       cex.lab = 1.5, xlim = zoom_ext[1:2], ylim = zoom_ext[3:4],
       xaxt = "n", yaxt = "n", bty="n")
       box(col=box_col,lty=1)
  plot(jitted_coordinates, add = TRUE, pch = point_pch, col = point_bg, bg = point_colors,
       lwd = bg_lwd, cex = point_size[3])
  plot(political_layer, add = TRUE, border = "black", lwd = 0.75)
  add_scale(zoom_ext)
  
  dev.off()
}



#count number of specimens in each zoom region (for legend)
a<-nrow(crop(coordinates,zoom1_extent)@coords)
b<-nrow(crop(coordinates,zoom2_extent)@coords)
c<-nrow(crop(coordinates,zoom3_extent)@coords)
d<-nrow(crop(coordinates,zoom4_extent)@coords)

a+b+c+d+1

#make a legend for species colors
group_species$x<- seq()
group_species$y<- 1

svg(paste0(figures, "Legend_species_horiz.svg"), height = 5, width = 3)
plot(1:10, 1:10)
legend(x=1, y=10, legend = paste0("W. ", group_species$species[-13]), 
      col = group_species$color[-13], pch = 16, cex=1,  horiz=F, title = "Species")
dev.off()
# NOW PUT THEM TOGHETER IN INKSCAPE




