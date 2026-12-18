# HP 50g (x50ng 2.7.0, ROM 2.15) — tanda 4: paquete 4 (16 dic 2026)
Modo exacto (-105 CF) salvo [aprox]. Entrada parseada con OBJ→ después de fijar el modo. Pila: nivel más alto primero.
Errores: Invalid Dimension #501h, Bad Argument Value #203h, Bad Argument Type #202h (los argumentos quedan en la pila).

D01 [exacto] 3 HILBERT → [[1 '1/2' '1/3']['1/2' '1/3' '1/4']['1/3' '1/4' '1/5']]  (fracciones como expresiones simbólicas)
D02 [aprox] 3. HILBERT → [[1. .5 .333333333333][.5 .333333333333 .25][.333333333333 .25 .2]]
D03 [1 2 3 4] VANDERMONDE → [[1 1 1 1][1 2 4 8][1 3 9 27][1 4 16 64]]
D04 { 1 2 3 4 } VANDERMONDE → igual que D03 (acepta lista)
D05 { X Y Z } VANDERMONDE → [[1 'X' 'X^2'][1 'Y' 'Y^2'][1 'Z' 'Z^2']]
D06 [[1 2][3 4]] [[5 6][7 8]] HADAMARD → [[5 12][21 32]]
D07 [1 2 3] [4 5 6] HADAMARD → [4 10 18]
D08 dimensiones distintas HADAMARD → Invalid Dimension #501h
D09 [[1 2][3 4]] 5 2 RCI → [[1 2][15 20]]
D10 [[1 2][3 4]] 5 3 RCI → Bad Argument Value #203h
D11 [[1 2][3 4]] 5 2. RCI → [[1 2][15 20]] (acepta índice real)
D12 [1 2 3] 5 2 RCI → [1 10 3] (acepta vector)
D13 [[1 2][3 4]] 5 1 2 RCIJ → [[1 2][8 14]]  (fila 2 += 5·fila 1)
D14 [[1 2][3 4]] 5 1 1 RCIJ → [[6 12][3 4]]
D15 [1 2 3 4 5 6] { 2 3 } RDM → [[1 2 3][4 5 6]]
D16 [[1 2 3][4 5 6]] { 3 2 } RDM → [[1 2][3 4][5 6]]
D17 [[1 2][3 4]] { 3 3 } RDM → [[1 2 3][4 0 0][0 0 0]] (rellena con 0)
D18 [[1 2 3][4 5 6]] { 4 } RDM → [1 2 3 4] (vector)
D19 [[1 2][3 4]] 3 RDM → Bad Argument Type #202h (número suelto no vale)
D20 [1 2 3] { 2 2 } RDM → [[1 2][3 0]]
D21 [[1 2][3 4]] AXL → { { 1 2 } { 3 4 } }
D22 { { 1 2 } { 3 4 } } AXL → [[1 2][3 4]]
D23 [1 2 3] AXL → { 1 2 3 }
D24 { 1 2 3 } AXL → [1 2 3]
D25 { { 1 2 } { 3 } } AXL → Invalid Dimension #501h
D26 [[1 2][3 4]] MAD → 4: -2  3: [[-2 1]['3/2' '-1/2']]  2: { [[1 0][0 1]] [[-4 2][3 -1]] }  1: 'X^2-5*X-2'
D27 [[2 1 0][1 3 1][0 1 4]] MAD → 18; [['11/18' '-2/9' '1/18']['-2/9' '4/9' '-1/9']['1/18' '-1/9' '5/18']]; { I3 [[-7 1 0][1 -6 1][0 1 -5]] [[11 -4 1][-4 8 -2][1 -2 5]] }; 'X^3-9*X^2+24*X-18'
D28 [[1 2][2 4]] MAD → 0; inversa con ∞ en las cuatro posiciones (corregido); { I2 [[-4 2][2 -1]] }; 'X^2-5*X'  (no da error)
D29 [aprox] [[1. 2.][3. 4.]] MAD → -2.; [[-2. 1.][1.5 -.5]]; { [[1 0][0 1]] [[-4. 2.][3. -1.]] }; 'X^2.+-5.*X-2.'
D30 [[1 2 3][4 5 6]] MAD → Invalid Dimension #501h
D31 VX = X (variable del polinomio de MAD)
Nota: los coeficientes matriciales de MAD son los de Faddeev–LeVerrier (adj(XI−A) = Σ Bk X^(n−1−k)).
