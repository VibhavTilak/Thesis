 awk 'FNR == 1 && NR != 1 {next} {print}' *Tabl
e.1.selections.txt > DFB_combined.txt


## this simply combines your raven annotaiton files of note level.