# HP 50g (x50ng, ROM 2.15) — tanda 7 (16 dic 2026), modo exacto
H11 [[2 0 0][0 3 0][0 0 4]] SYLVESTER → D=['1/2' '1/3' 4]  P=[[2 0 0][0 3 0][0 0 1]]  (no ordena, deja fracciones)
H12 [[0 1][1 1]] SYLVESTER → D=[-1 1]  P=[[1 0][1 1]]  (a11=0: pivotea sin error)
H13 [[0 1 1][1 0 1][1 1 0]] SYLVESTER → D=['-1/2' '1/2' -2]  P=[[-2 0 0][2 1 1][0 '-1/2' '1/2']]
H21 3 IDN ISOM → { 0 } 1
H22 [[-1 0 0][0 -1 0][0 0 1]] ISOM → { [0 0 -1] 'π' } 1
H23 [[0 -1 0][1 0 0][0 0 -1]] ISOM → { [0 0 -1] 'π/2*-1' } -1
H3 [[1 2][2 4]] « DOT » GRAMSCHMIDT → [['1/√5' '2/√5']['?' '?']]  (base dependiente: no da error, fila '?')
