library (tidyverse)

data <- read_csv("deltapananlyes_notelvle_andRunSeperatelyFORMtif.csv")
Species <- Species
SPECIES <- c("BCFU", "DFB", "INSB", "INWE", "JUBA", "OHTH", "PTFB", "RFB", "RWB", "WBBFC", "YBB")
POPULATION <- "Region"
Variables <- c(LISTTT)



medians <- data %>% #~ introduces functons to apply to the data in sumarise function, .x is variables values and .groups="drop" removes the grouping
  group_by(across(all_of(c(Species, POPULATION)))) %>%
  summarise(across(all_of(Variables), ~median(.x, na.rm = TRUE)), .groups="drop")


#The main idea: We find where each population's median lies in the pooled distribution of all 
#44 populations. The result is its percentile coordinate for that acoustic variable.

data$Group <- interaction(data[[Species]], data [[POPULATION]], drop = TRUE)
populations <- split(data, data$Group)
percentiles <- medians 
for (v in Variables) {percentiles[[v]] <- sapply(seq_len(nrow(medians)), function(i) {   #I define two functions here, one on v in variables, and other median function
  m <- medians[[v]][i] if (is.na(m)) return(NA_real_)
### AI USAGE FOR CHECKING; Prompt: debug the ending line of function to find where the population's 
### median falls in the combined distribution of all 44 populations, with every population contributing equally.
  mean(sapply(populations, function(x) mean(x[[v]] <= m, na.rm=TRUE)), na.rm=TRUE) * 100}) }
  


# Will define the functions seperately as DeltaP was originally written for MATLAB!
# pairing comparisons.. ngo vs sgo and spg vs npg..
population_pairs <- list(c("NGO","SGO"), c("NPG","SPG"))

#store data at two levels uk, overall and for each variable
population_variable_differences <- list()
overall_population_differences <- list()
k <- 1

### AI USAGE : Prompt, ""How"" to loop the code for each variables seperately across 1. all the populations
### 2. Across each variable for each species. 
### The manually written code resumes after, ###Calculate dealtp for each acoustic variable (46th line)
for (s in unique(data[[SPECIES]])) { for (p in population_pairs) {
    
    #Extract the percentile coordinates for the two populations
    population_Goa <- percentiles %>% filter(.data[[SPECIES]] == s, .data[[POPULATION]] == p[1]) %>% select(all_of(Variables))
    population_Palghat <- percentiles %>% filter(.data[[SPECIES]] == s, .data[[POPULATION]] == p[2]) %>% select(all_of(Variables))
    
    #Calculate dealtp for each acoustic variable
    variable_deltaP <- as.numeric(unlist(population_Goa)) - as.numeric(unlist(population_Palghat))
    
    ## Store variable wise population differences
    population_variable_differences[[k]] <- tibble(Species=s, Population_Comparison=paste(p, collapse="-"), Variable=Variables, DeltaP=variable_deltaP)
    
    ## Calculate overall multivariate deltap across the 19 variables
    overall_population_differences[[k]] <- tibble(Species=s, Population_Comparison=paste(p, collapse="-"), Overall_DeltaP=sqrt(sum(variable_deltaP^2)))
    
    k <- k+1 }}
  

#Combine results into tables
population_variable_differences <- bind_rows(population_variable_differences)
overall_population_differences <- bind_rows(overall_population_differences)

#Export rsults
write_csv(percentiles, "DeltaP_percentile_coordinates.csv")
write_csv(population_variable_differences, "DeltaP_population_variable_differences.csv")
write_csv(overall_population_differences, "DeltaP_overall_population_differences.csv")

## Fninshed :
                                                             

