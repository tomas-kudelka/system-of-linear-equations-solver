;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;;;;
;;;; File: kudelka-1-tests.rkt
;;;; Author: Tomáš Kudělka
;;;;
;;;; Description:
;;;;   Tests for kudelka-1.rkt
;;;;

#lang racket
(require math/matrix)
(require "kudelka-1.rkt")

(printf "Tests ------------------------------------------------------------------------------\n\n")

(printf "Vector b dimension\n")
(vector-dim vec-b)

(printf "Vector e_2\n")
(vector-e_i 3 2)

(printf "Augmented matrix\n")
(augmented-matrix mat-A vec-b)

(printf "Place into I_4\n")
(place-into-identity-matrix 4 2 (matrix ([11 12]
                                         [13 14])))

(printf "Householder matrix\n")
(householder-matrix vec-b)

(printf "Submatrix column vector\n")
(submat-col-vector (matrix [[1 2 3]
                            [4 5 6]
                            [7 8 9]])
                   1)

(printf "Eliminate using Householder matrices\n")
(householder-eliminate (augmented-matrix mat-A vec-b))

(printf "\n")

(printf "LLM generated tests ----------------------------------------------------------------\n\n")

;; 1. Soustava 2x2 s přesnými celočíselnými normami
;; Očekávaný výsledek: (2 -1)^T
(printf "Test 1: 2x2 system -> expected (2 -1)^T\n")
(householder-solve (matrix ([3  4]
                            [4 -3]))
                   (vector (list 2 11)))

;; 2. Matice s nulami na diagonále
;; Očekávaný výsledek: (1 2 3)^T
(printf "Test 2: Zeros on diagonal -> expected (1 2 3)^T\n")
(householder-solve (matrix ([0  1 2]
                            [1  0 3]
                            [4 -3 8]))
                   (vector (list 8 10 22)))

;; 3. Už horní trojúhelníková matice
;; Očekávaný výsledek: (1 -2 3)^T
(printf "Test 3: Already upper triangular -> expected (1 -2 3)^T\n")
(householder-solve (matrix ([2 3 -1]
                            [0 4  2]
                            [0 0  5]))
                   (vector (list -7 -2 15)))

;; 4. Větší soustava 4x4
;; Očekávaný výsledek: (1 2 3 4)^T
(printf "Test 4: 4x4 system -> expected (1 2 3 4)^T\n")
(householder-solve (matrix ([1 2 3 4]
                            [2 5 2 1]
                            [2 1 5 2]
                            [4 2 1 3]))
                   (vector (list 30 22 27 23)))

;; 5. Triviální soustava 1x1 se záporným prvkem
;; Očekávaný výsledek: (3)^T
(printf "Test 5: 1x1 system -> expected (3)^T\n")
(householder-solve (matrix ([-5]))
                   (vector (list -15)))

;; 6. Singulární řešitelná soustava (nekonečně mnoho řešení)
;; Očekávaný výsledek: #<void>
(printf "Test 6: Infinitely many solutions -> expected #<void>\n")
(householder-solve (matrix ([1 2 3]
                            [0 0 4]
                            [0 0 5]))
                   (vector (list 3 4 5)))

;; 7. Neřešitelná soustava
;; Očekávaný výsledek: #<void>
(printf "Test 7: No solution -> expected #<void>\n")
(householder-solve (matrix ([1 2 3]
                            [2 4 6]
                            [1 1 1]))
                   (vector (list 6 10 3)))