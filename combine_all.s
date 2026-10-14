 awk 'FNR == 1 && NR != 1 {next} {print}' *Tabl
e.1.selections.txt > DFB_combined.txt
