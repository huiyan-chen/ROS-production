# Typeset the control name with a true subscript in plot labels.
chemical_labels <- function(values) {
  control <- paste0("ddH", "\u2082", "O")
  as.expression(lapply(as.character(values), function(value) {
    position <- regexpr(control, value, fixed = TRUE)[1L]
    if (is.na(position) || position < 0L) return(value)
    before <- substr(value, 1L, position - 1L)
    after <- substring(value, position + nchar(control))
    bquote(.(before) * plain(ddH)[2] * plain(O) * .(after))
  }))
}

# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

#ROS-Huiyan

detach()

# define the working directory
setwd("C:\\Users\\chenh\\Desktop\\ros homo\\home\\gp2\\gp2 d2")


# read.table allows to specify the options of the file format
#Matr <- read.table("GermanFlora_forR.csv", header = TRUE, sep = ";", dec=",")

ROS1 <- read.csv("gp2 d2.csv", fileEncoding = "UTF-8")



attach(ROS1)

str(ROS1)

library(tidyr)
TROS <- data.frame(ROS1$Cycle.Nr.,gather(ROS1, "Cycle.Nr.", "RLU", 2:62))
seROS <- separate(TROS,ROS1.Cycle.Nr., into = c("group", "sample"),sep=1)
sepROS <- separate(seROS,Cycle.Nr., into = c("useless", "cycles"),sep=1)
str(sepROS)

library(dplyr)
library(plyr)
cycless <- as.numeric(sepROS$cycles)
time <- cycless*2-2
summary(time)
Treatments <- as.factor(sepROS$group)
Treatments <- revalue(Treatments, c("A"="Col-0+Flagellin22","B"="Col-0+ddH₂O","C"="spe2+ddH₂O","D"="spe2+Flagellin22"))
                                    #,"E"="Col-0+ddH₂O1","F"="Col-0+Flagellin221","G"="SPE7-GFP+ddH₂O","H"="SPE7-GFP+Flagellin22"
FinalROS <- data.frame(select(sepROS, -useless,-group),time,Treatments)
str(FinalROS)


library(Rmisc)
StaROS <- summarySE(FinalROS, measurevar="RLU", groupvars=c("Treatments","time"))
str(StaROS)

library(ggplot2)
library(ggpubr)
library(ggsci)
#PROS <- ggplot(StaROS, aes(x=time, y=RLU,colour=treatments, group=treatments)) +
#  geom_errorbar(aes(ymin=RLU-se, ymax=RLU+se), width=.1) +
#  geom_line() +
#  geom_point()
#ggpar(PROS, palette = "npg")

# The errorbars overlapped, so use position_dodge to move them horizontally
pd <- position_dodge(0.1) # move them .05 to the left and right

  ggplot(StaROS, aes(x=time, y=RLU, colour=Treatments, group=Treatments)) +
  geom_errorbar(aes(ymin=RLU-se, ymax=RLU+se), colour="black", width=4, position=pd) +
  geom_line(position=pd,size=1.2) +
  geom_point(position=pd, size=1, shape=20) + # 21 is filled circle
  xlab("Time (min)") +
  ylab("Luminesence (RLU)") +
  color_palette("npg", labels = chemical_labels) +
  ggtitle("ROS Brust") +
  expand_limits(x = c(0, 120), y = c(0, 7500)) +                        # Expand y range
  theme_bw() +

  theme(panel.border=element_rect(size=2),
        title= element_text(face = "bold", size = 12),
        axis.title = element_text(face = "bold",size = 12),
        axis.text = element_text(face = "bold",size = 12),
        legend.background=element_rect(fill = NA, colour = NA),
        legend.text=element_text(face = 3, size = 11),
        legend.justification=c(1,1),
        legend.position=c(1,1))  # Position legend in bottom right

write.table(FinalROS,file="SPE2-1 RLU.csv",sep = ",", fileEncoding = "UTF-8")
##580*415