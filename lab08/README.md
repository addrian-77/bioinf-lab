Make a software implementation in which the native design of the Global Sequence Alignment is used to align 2 sequences

S1: ATCCGTTAC
S2: CGAT

Part 1:
Create a matrix, put S1 as the columns, S2 as the rows
Leave the point at (0,0) empty for both sequences, so the columns are {'', A, T, C, C, G, T, T, A, C}, rows are {'', C, G, A, T}

Define the parameters:
match = +2
mismatch = -1
gap = -2

the first row and column are filled with gap values (i * gap and j * gap)

a[i][j] = max((a[i-1][j-1] + S(xi, yj)), (a[i-1][j] + gap), (a[i][j-1] + gap))

The values of S(xi, yj):
match (+2) if xi = yj
mismatch (-1) if xi != yj 

Following these steps will result in a heatmap

Part 2:
Creating a trace using the heatmap:
-Choose any starting point (click a point in the resulting heatmap)
-navigating back to an edge (towards top and left) is the inverse operation of creating the heatmap:
    -> take TA, TB. Add the nucleotides to each array, using these rules (the reverse of creating the heatmap):
        - if a[i][j] == a[i-1][j-1] + S(xi,yj): add S1[j] to TA and S2[i] to TB   # we moved top and left
        - if a[i][j] == a[i-1][j] + gap: add S2[i] to TA, gap character to TB   # we moved top
        - if a[i][j] == a[i][j-1] + gap: add S1[j] to TB, gap character to TA   # we moved left
    -> Repeat until reaching the top left corner, then highlight the trace on the heatmap, also display the TA and TB traces (backwards) as the aligned sequences
    