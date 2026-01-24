rm(list=ls())

options(stringsAsFactors = F)

setwd("C:/Users/ramis/OneDrive/Desktop/BIOINFORMETICS 2/Network-Medicine(Alzheimer's dataset)/SWIMmer/code")
######################################
source("src/script/getLibrary.R")
source("src/script/getSource.R") #run this line if you do changes in parameters in config file
######################################
getLibrary() #~/Documents/SWIMmeR/code/src/script/getLibrary.R
getSource() 
input_parameter <- config() #this run all the parameters in the config, import all the default settings
path<-input_parameter$path
path
input_file <- inputFiles() #we are importing our input data i.e matrix and lists
output_file <- outputFiles()

###################################

names(input_file)
#"data"    "control" "case"
class(input_file) #it is a list
names(output_file)
names(input_parameter)
dim(input_file$data)  # rows x columns 19460   522, it is a data frame
length(input_file$control)  #238 control samples, all the names of the control
length(input_file$case) #284 case samples

######################################

#module 1
#we will obtain the DEG(differently expressed genes) through below function
data <- ExploratoryDataAnalysis() #that is 4615 x 522
names(data)


#module 2 
#create the network with highly correlated genes 
network <- NetworkAnalysis(data, checkNetIntegrity = F, screePlot = F) #turn to T true when needed the plots
names(network)
# nodes 3945
# edges  1232979


#module 3 #give us the switch genes
switch <- SwitchMining() 
names(switch)

#######
saveParameters()#it is also a list
######

#module 4
if(input_parameter$removal_node == "yes") resilience <- ResilienceAnalysis() 
names(resilience)
