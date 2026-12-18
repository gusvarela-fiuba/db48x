# HP 50g (x50ng 2.7.0, ROM 2.15) — tanda 3: LSQ / RSD / RANK / TRACE / SNRM (16 dic 2026)
Modo STD aproximado. Orden de argumentos: `b A LSQ` (b nivel 2, A nivel 1); `A b LSQ` da "Invalid Dimension" #501h. `B A Z RSD` devuelve B − A·Z.
LSQ subdeterminado y rango deficiente: solución de norma mínima (A⁺b). RANK no descarta 1E-13. TRACE de compleja da complejo (4.,0.). SNRM = norma 2 (mayor valor singular); de un vector, norma euclídea.

C1  [6 5 7 10] [[1 1][1 2][1 3][1 4]] LSQ → [3.5 1.4]
C2  [[1 1][1 2][1 3][1 4]] [6 5 7 10] LSQ → Invalid Dimension #501h
C3  [6 5 7 10] A DUP2 LSQ RSD → [1.1 -1.3 -.7 .9]
C4  [1 2] [[1 2 3][4 5 6]] LSQ → [-5.55555555556E-2 .111111111111 .277777777778]
C5  [1 2 3] [[1 2][2 4][3 6]] LSQ → [.2 .4]
C6  [[1 2 3][4 5 6][7 8 9]] RANK → 2
C7  [[1 2][3 4]] RANK → 2
C8  [[1 2][2 4][3 6]] RANK → 1
C9  [[1 0][0 1E-13]] RANK → 2
C10 [[1 2 3][4 5 6][7 8 10]] TRACE → 16
C11 [[1 (0,1)][2 3]] TRACE → (4.,0.)
C12 [[1 2][3 4][5 6]] SNRM → 9.52551809156
C13 [[1 2 3][4 5 6][7 8 10]] SNRM → 17.4125051668
C14 [1 2 3] SNRM → 3.74165738677
C15 [[1 2][3 4]] [[2 0][0 2]] [[.5 1][1.5 2]] RSD → [[0 0][0 0]]
C16 [1 2] [[1 2 3][4 5 6]] DUP2 LSQ RSD → [-4.E-13 -6.E-13]
C17 [1 2 3] [[1 2][2 4][3 6]] DUP2 LSQ RSD → [0 0 0]
C18 [[2 0 0][0 3 4][0 4 9]] SCHUR → Q=[[0 0 1][.4472135955 .894427191 0][.894427191 -.4472135955 0]] T=[[11 2.E-14 0][0 1 0][0 0 2]] (mismo orden 11,1,2 que EGV B17: el bloque desacoplado de 2 va al final)
