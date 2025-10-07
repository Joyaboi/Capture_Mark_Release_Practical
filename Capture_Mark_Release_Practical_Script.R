#### CMR ####
T1 <- 1
T2 <- 6
T3 <- 3
T4 <- 3
T5 <- 4
T6 <- 2
T7 <- 3
T8 <- 3
T9 <- 6
T10 <-5
Trial <- c(T1,T2,T3,T4,T5,T6,T7,T8,T9,T10)
PopSize <- (20*10)/Trial
PopSize
AvgPopSize <- (sum(PopSize)/10)
AvgPopSize
####Install Packages####
# Install (if needed) and load: tidyr, dplyr, marked, ggplot2
pkgs <- c("tidyr", "dplyr", "ggplot2", "marked")

# Install any missing CRAN packages first
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) {
  install.packages(to_install, dependencies = TRUE)
}

# If 'marked' failed to install from CRAN, try GitHub as a fallback
if (!requireNamespace("marked", quietly = TRUE)) {
  message("Attempting to install 'marked' from CRAN...")
  try(install.packages("marked", dependencies = TRUE), silent = TRUE)
  
  if (!requireNamespace("marked", quietly = TRUE)) {
    message("CRAN install of 'marked' failed; trying GitHub via 'remotes'...")
    if (!requireNamespace("remotes", quietly = TRUE)) {
      install.packages("remotes")
    }
    remotes::install_github("jlaake/marked")
  }
}

# Load packages
invisible(lapply(c("tidyr", "dplyr", "ggplot2", "marked"), function(p) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}))

# Verify versions
sapply(c("tidyr", "dplyr", "ggplot2", "marked"), function(p) as.character(packageVersion(p)))
####Load Sparrow Recapture Dataset and Format It####
longdata <- read.table("D:/Desktop/UoE/Biodiversity Under Pressure/CMR_Practical/CMR practical_og_files/CMR practical/sparrowrecap.txt", header=T)
head(longdata)
#look at the number of unique individuals in the dataframe
length(unique(longdata$id))
#look at similar number of observations of males and females 
table(longdata$sex)
#look at captures from 1998-2007
table(longdata$year)
#look at at 4 different island locations
table(longdata$island)
#format the data, "don't worry about the details"
temp <- longdata[,1:2] 
temp$detect <- 1 
temp <- temp %>%
  distinct() %>%
  spread(year, detect, fill = 0) %>% 
  group_by(id) %>%
  unite("ch", 2:tail(names(.),1), sep = "")
sparrow <- as.data.frame(temp) # new dataframe called sparrow
head(sparrow)
#add back some of the info
sparrow$island <- longdata$island[match(sparrow$id, longdata$id)] 
# this creates a new column called island in the sparrow df...
# using the entry from the island column in the longdata df... 
# where id in the sparrow df matches the id in the longdata df
sparrow$sex <- as.factor(longdata$sex[match(sparrow$id, longdata$id)])
sparrow <- droplevels(subset(sparrow, select = -id)) # remove id column so capture histories appear in first column
head(sparrow)
####Simple Cormack-Jolly-Seber Model####
#this model estimates apparent survival and detection probability for open populations

mod1 <- crm(sparrow) # capture-mark-recapture (cmr) model
mod1 # examine model and coefficient estimates

mod1 <- cjs.hessian(mod1) # refit model with precision estimates

#Transform data back into a data scale from a logic scale
mod1$results$reals
plogis(mod1$results$beta$Phi)
plogis(mod1$results$beta$p)
predict(mod1, newdata=data.frame(sex = c('Female', 'Male')), se=T) # N.b. In this case, there are no groups or covariates in the model and so the 'newdata' argument is not used 

####Including Static Covariates####
#Add complexity to our models and allow for the detection probability to vary between islands

sparrow.proc <- process.data(sparrow) # built in function for data processing

str(sparrow.proc)
head(sparrow.proc[[1]])
head(sparrow.proc$data)

sparrow.ddl <- make.design.data(sparrow.proc) # built in function for building design matrix 
str(sparrow.ddl)
head(sparrow.ddl[[1]])
head(sparrow.ddl$Phi)

# specify model formulation: capture probability depends on island
p.island <- list(formula=~island) 

mod2 <- crm(sparrow.proc, 
            sparrow.ddl, 
            model.parameters = list(p = p.island), 
            accumulate=FALSE, hessian = TRUE)
mod2$results$reals

#Utilize AIC to help distinguish the best model
(mod2$results$AIC) # detection probability depends on island
(mod1$results$AIC) # constant detection probability 
#The lower AIC value indicates a better fit, so we will accept the island-based model
#####Does survival probabilities differ between islands#####
# specify model formulation: survival probability depends on island
sparrow.proc <- process.data(sparrow) # built in function for data processing
sparrow.ddl <- make.design.data(sparrow.proc) 
Phi.island <- list(formula=~island) # survival probability depends on island
p.island <- list(formula=~island) # detection probability depends on island

mod3 <- crm(sparrow.proc, 
            sparrow.ddl, 
            model.parameters = list(Phi = Phi.island, 
                                    p = p.island), 
            accumulate=FALSE, hessian = TRUE)
mod3$results$reals
(mod3$results$AIC) # survival and detection probability depends on island
(mod2$results$AIC) # detection probability depends on island
#AIC value of the new model is slightly higher, so the extra term doesn't improve it and we can ignore it
#####Does Survival probability vary between the sexes#####
sparrow.proc <- process.data(sparrow)
sparrow.ddl <- make.design.data(sparrow.proc)

fit.models <- function() {
  Phi.dot <- list(formula=~1) # constant survival
  Phi.sex <- list(formula=~sex) # survival differs between sexes
  Phi.island <- list(formula=~island) # survival differs between islands
  Phi.sex.island <- list(formula=~sex+island) # survival differs between sexes and islands
  p.dot <- list(formula=~1) # constant detection
  p.sex <- list(formula=~sex) # detection probability differs between sexes
  p.island <- list(formula=~island) # detection probability differs between islands
  p.sex.island <- list(formula=~sex+island) # detection probability differs between sexes and islands
  cml <- create.model.list(c("Phi","p"))
  results <- crm.wrapper(cml, data=sparrow.proc, ddl=sparrow.ddl,
                         external=FALSE, accumulate=FALSE, hessian=TRUE)
  return(results)
}

sparrow.models <- fit.models() # run function 
sparrow.models # display model table
#We accept the simplest model with the highest AIC score (+/-2)
mod4 <- sparrow.models[[2]]

ggplot(mod4$results$reals$p, aes(island, estimate, ymin=lcl, ymax=ucl)) + 
  geom_errorbar(width=0.2) + geom_point() + ylim(0,1) + ylab('Detection probability')
#Extract sex and island differences in survival from similar models to see the differences aren't big
mod5 <- sparrow.models[[10]]
ggplot(mod5$results$reals$Phi, aes(sex, estimate, ymin=lcl, ymax=ucl)) + 
  geom_errorbar(width=0.2) + geom_point() + ylim(0,1) + ylab('Survival')
#Do the same for the island
mod6 <- sparrow.models[[6]]
ggplot(mod6$results$reals$Phi, aes(island, estimate, ymin=lcl, ymax=ucl)) + 
  geom_errorbar(width=0.2) + geom_point() + ylim(0,1) + ylab('Survival')
####Including Time Varying Covariates####
#Test whether survival (or detection) probabilities differ depending on a factor that varies over time
#In this case, that factor will be a very cold winter
sparrow.ddl$Phi$cold <- "Cold" # new column 
sparrow.ddl$Phi$cold[sparrow.ddl$Phi$time==2 | sparrow.ddl$Phi$time==5 | sparrow.ddl$Phi$time==8] <- "VeryCold" # very cold winters between capture events 2 and 3, 5 and 6, and 8 and 9

head(sparrow.ddl$Phi)

Phi.cold <- list(formula=~cold) 
p.island <- list(formula=~island) 

mod7 <- crm(sparrow.proc, 
            sparrow.ddl, 
            model.parameters = list(Phi = Phi.cold, 
                                    p = p.island), 
            accumulate=FALSE, hessian = TRUE)

mod7$results$reals

(mod7$results$AIC) # survival probability depends on cold, detection probability depends on island
(mod4$results$AIC) # detection probability depends on island

ggplot(mod7$results$reals$Phi, aes(cold, estimate, ymin=lcl, ymax=ucl)) + 
  geom_errorbar(width=0.2) + geom_point() + ylim(0,1) + ylab('Survival')
#The model including an effect of cold on survival probability has a higher AIC, so there is no evidence that survival varied depending on our made-up variable.

#####Time varying survival and recapture probabilities#####
#Test whether survival and detection probabilities varied each year during the study period
sparrow.proc <- process.data(sparrow)
sparrow.ddl <- make.design.data(sparrow.proc)

fit.models <- function() {
  Phi.dot <- list(formula=~1) # constant survival
  Phi.time <- list(formula=~time) # survival varies over time
  p.island <- list(formula=~island) # detection probability differs between islands
  p.time <- list(formula=~time) # detection probability varies over time
  p.island.time <- list(formula=~island+time) # detection probability varies over time and differs between islands
  cml <- create.model.list(c("Phi","p"))
  results <- crm.wrapper(cml, data=sparrow.proc, ddl=sparrow.ddl,
                         external=FALSE, accumulate=FALSE, hessian=TRUE)
  return(results)
}

sparrow.models <- fit.models() # run function 

sparrow.models # display model table

mod8 <- sparrow.models[[2]]

(mod8$results$AIC) # detection probability varies over time and depends on island
(mod4$results$AIC) # detection probability depends on island
#okay mod8 is the mod we'll use. Time to plot it.

ggplot(mod8$results$reals$p, aes(time, estimate, ymin=lcl, ymax=ucl, col=island, group=island)) + 
  geom_errorbar(width=0, position=position_dodge(width=1)) + geom_point(position=position_dodge(width=1)) + 
  ylim(0,1) + ylab('Detection probability')

#####Results#####
#Detection probability was pretty low in some years
#There isn't strong support that survival probability varied with any of our tested covarieties
#The next step would be to conduct Goodness-of-fit tests to see whether our data violates basic assumptions of the CJS model
#Those assumptions are which are that animals have equal detection probabilities and equal survival
#R2ucare package tests whether etection depends on when an animal is first marked, and whether marking affects survival.

#Git