# HP 50g (x50ng 2.7.0, ROM 2.15) — tanda 5: paquete 5 (16 dic 2026), modo exacto
KER / IMAGE / BASIS devuelven listas de vectores en forma escalonada reducida.
G01 [[1 2 3][4 5 6][7 8 9]] KER → { [-1 2 -1] }
G02 [[1 2][3 4]] KER → { }
G03 [[1 2][2 4]] KER → { [2 -1] }
G04 [[1 2 3][4 5 6][7 8 9]] IMAGE → { [1 0 -1] [0 1 2] }
G05 [[1 2][2 4]] IMAGE → { [1 2] }
G06 { [1 2 3] [1 1 1] [2 3 4] } BASIS → { [1 0 -1] [0 1 2] }
G07 [[1 2 3][1 1 1][2 3 4]] BASIS → igual (acepta matriz, por filas)
G08 { [1 2 0] [0 1 0] } { [1 0 0] [0 1 0] } IBASIS → { [1 0 0] [0 1 0] }
G09 { [1 0 0] } { [0 1 0] } IBASIS → pila vacía (ni siquiera { })
G10 GRAMSCHMIDT con 1 argumento → Too Few Arguments #201h; G11 con « DOT » y G12 con « * -1 1 ROT 'X' ∫ » → Bad Argument Type #202h. Sintaxis correcta pendiente.
PMINI devuelve UNA matriz aumentada; última columna = polinomios; el mínimo está en la última fila.
G13 [[1 1 0][0 1 0][0 0 2]] PMINI → [[1 0 0 0 1 0 0 0 0 '-(X^2-2*X)'][0 1 0 0 0 0 0 0 0 '-(X^2-3*X+2)'][0 0 0 0 0 0 0 0 1 'X^2-2*X+1'][0 0 0 0 0 0 0 0 0 'X^3-4*X^2+5*X-2']]
G14 [[2 0][0 2]] PMINI → [[1 0 0 1 1][0 0 0 0 'X-2'][0 0 0 0 'X^2-4']]
G15 [[1 2][3 4]] PMINI → [[1 0 0 1 1][0 2 3 3 'X-1'][0 0 0 0 'X^2-5*X-2']]
JORDAN devuelve 4 niveles: 4: polinomio mínimo, 3: característico, 2: lista etiquetada de vectores (:valor: o :Char:/:Eigen:), 1: vector de autovalores.
G16 [[1 1 0][0 1 0][0 0 2]] JORDAN → 'X^3-4*X^2+5*X-2' 'X^3-4*X^2+5*X-2' { :2: [0 0 1] :Char: 1: [1 -1 0] :Eigen: 1: [-1 0 0] } [2 1 1]
G17 [[2 1][1 2]] JORDAN → 'X^2-4*X+3' 'X^2-4*X+3' { :3: [1 1] :1: [1 -1] } [3 1]
G18 [[1 2][3 4]] JORDAN → 'X^2-5*X-2' 'X^2-5*X-2' { :'-((-5+√33)/2)': [2 '-((-3+√33)/2)'] :'(5+√33)/2': [2 '(3+√33)/2'] } ['-((-5+√33)/2)' '(5+√33)/2']
SYLVESTER: nivel 2 = D (vector), nivel 1 = P (triangular superior), A = Pᵀ·diag(D)·P.
G19 [[1 2][2 3]] → [1 -1] [[1 2][0 1]]
G20 [[2 1 0][1 3 1][0 1 4]] → ['1/2' '2/5' '18/5'] [[2 1 0][0 '5/2' 1][0 0 1]]
G21 [[0 1][1 0]] → ['1/2' -2] [[1 1]['-1/2' '1/2']]
G22 [[1 2][3 4]] → "Non-symmetric matrix" #DE37h
ISOM: 2D rotación → ángulo 1; reflexión → vector -1. 3D rotación → { eje ángulo } 1; reflexión → vector normal -1. No isometría → Bad Argument Type #202h. (Deja modo RAD.)
G23 [[0 -1][1 0]] → 'π/2' 1
G24 [[0 1][1 0]] → [-1 1] -1
G25 [[0 0 1][1 0 0][0 1 0]] → { [-1 -1 -1] '2*π/3*-1' } 1
G26 [[1 0 0][0 1 0][0 0 -1]] → [0 0 -1] -1
G27 [[1 2][3 4]] → Bad Argument Type #202h
MKISOM: G28, G29, G31 reconstruyen exacto la matriz original. G30 (rotación 3D) la deja sin simplificar (COS/SIN, √3*√3).
G32 { [-1 2 -1] 'π' } 1 MKISOM → matriz con √6*√6 sin simplificar; G33 { 'π/2' } 1 → I3; G34 { [1 1] } -1 → −I3 (no son ejemplos oficiales).

## GRAMSCHMIDT (resuelto)
Ayuda CAS: "Gram-Schmidt orthonormalization/scalar product def. by a program", ejemplo 'GRAMSCHMIDT([1,X],« → P Q « PREVAL(INTVX(P*Q),-1,1) » »)'.
Base como VECTOR (o matriz, un vector por fila), no lista; producto interno = programa de 2 argumentos. Resultado ortonormal, sin simplificar.
G41 [[1 1 0][1 0 1][0 1 1]] « → U V « U V DOT » » GRAMSCHMIDT → [['1/√2' '1/√2' 0]['1/(1/2*√6*2)' '-1/(1/2*√6*2)' '1/(1/2*√6)']['-2/(2/3*√3*3)' '2/(2/3*√3*3)' '2/(2/3*√3*3)']]  (= 1/√6, 2/√6, 1/√3)
G42 igual con « DOT »
G45 [1 'X' 'X^2'] « → P Q '∫(-1,1,P*Q,X)' » GRAMSCHMIDT → ['1/√2' 'X/(1/3*√6)' '(3*X^2-1)/3/(2/15*√10)']  (Legendre normalizados)
Falla: lista como base (Bad Argument Type); variante PREVAL/INTVX desde programa da ∞ y ?.
