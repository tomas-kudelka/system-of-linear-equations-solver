;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;;;;
;;;; File: kudelka-1.rkt
;;;; Author: Tomáš Kudělka
;;;;
;;;; Description:
;;;;   Assumes that A is a square matrix.
;;;;   Solves the system only if it has exactly one solution.
;;;;
;;;; 1. zápočtový úkol
;;;;   Vytvořte funkci, která řeší soustavu lineárních rovnic
;;;;   pomocí Hausholderových matic. Na vstupu bude libovolná
;;;;   čtvercová matice A a sloupcový vektor příslušné velikosti b.
;;;;   Výstupem bude sloupcový vektor řešení x.
;;;;   Nezapomeňte ověřit, že je soustava řešitelná.
;;;;

#lang racket
(require math/matrix)
(provide (all-defined-out)) ; for testing purposes

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;;;
;;; Vectors
;;;
;;; Vectors are represented as matrices with one column.
;;;

(define (vector components)
  (list->matrix (length components) 1 components))

(define (vector-dim vec)
  (matrix-num-rows vec))

(define (vector-e_i dim i)
  (vector (map (lambda (j) (if (= j i) 1 0)) (range 1 dim))))

;; https://docs.racket-lang.org/math/matrix_inner.html#(part._matrix~3ainner)
(define (vector-norm vector)
  (matrix-2norm vector))

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;;;
;;; Helpers
;;;

(define (augmented-matrix mat-A vec-b)
  (matrix-augment (list mat-A vec-b)))

(define (solvable-p mat-A vec-b)
  (= (matrix-rank mat-A)
     (matrix-rank (augmented-matrix mat-A vec-b))))

(define (exactly-one-solution-p mat-A vec-b)
  (and (solvable-p mat-A vec-b)
       (= (matrix-rank mat-A)
          (matrix-num-cols mat-A))))

(define (range lower-bound upper-bound)
  (if (> lower-bound upper-bound)
      '()
      (cons lower-bound (range (+ lower-bound 1) upper-bound))))

(define (almost-zero-p num)
  (< (abs num) (expt 10 -12)))

(define (small-to-zero num)
  (if (almost-zero-p num) 0 num))

(define (map-small-to-zeros mat)
  (matrix-map small-to-zero mat))

(define (sum lst)
  (foldr + 0 lst))

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;;;
;;; Solver
;;;

(define (householder-matrix vec)
  (matrix- (identity-matrix (vector-dim vec))
           (matrix-scale (matrix* vec (matrix-transpose vec))
                         (/ 2 (matrix-dot vec vec)))))

;; Places MAT into an identity matrix of given dimension RES-MAT-DIM
;; with an OFFSET from left and top.
;; Assumes that A is a square matrix.
(define (place-into-identity-matrix res-mat-dim offset mat)
  ;; Representing matrices as functions makes this easy.
  (let* ([identity-mat (lambda (row-idx col-idx)
                         (if (= row-idx col-idx) 1 0))]
         [mat (lambda (row-idx col–idx)
                (matrix-ref mat row-idx col–idx))]
         [res-mat (lambda (row-idx col-idx)
                    (if (or (< row-idx offset)
                            (< col-idx offset))
                        (identity-mat row-idx col-idx)
                        (mat (- row-idx offset) (- col-idx offset))))])
    (build-matrix res-mat-dim res-mat-dim res-mat)))
    
;; Bělohlávek - Machine learning and data mining 2 (Matrix decompositions) - slide 70/139
;; Constructs matrix H from COL-VEC based on the corollary cited above.
;; Then places H into RES-MAT-DIM x RES-MAT-DIM identity matrix with offset equal to COL-IDX.
;; Assumes that A is a square matrix.
(define (nullifying-matrix res-mat-dim col-idx col-vec)
  (let ([col-vec-norm-*-e_1
         (matrix-scale (vector-e_i (vector-dim col-vec) 1 )
                       (vector-norm col-vec))])
    (if (matrix= col-vec col-vec-norm-*-e_1)
        (identity-matrix res-mat-dim)
        (place-into-identity-matrix res-mat-dim
                                    col-idx
                                    (householder-matrix
                                     (matrix- col-vec col-vec-norm-*-e_1))))))

;; Returns the column vector of MAT at index COL-IDX but removes the first COL-IDX components.
(define (submat-col-vector mat col-idx)
  (submatrix mat
             (range col-idx (- (matrix-num-rows mat) 1))
             (list col-idx)))

;; Transforms AUGMENTED-MAT to row echelon form using Householder matrices.
;; Assumes that A is a square matrix.
(define (householder-eliminate augmented-mat)
  (let* ([augmented-mat-num-rows (matrix-num-rows augmented-mat)]
         [col-indices (range 0 (- augmented-mat-num-rows 1))]
         [elimination-step
          ;; Racket's foldl is different than the one in Haskell and Lisp's reduce.
          ;; So the parameter order must be different.
          ;; https://docs.racket-lang.org/reference/pairs.html#%28def._%28%28lib._racket%2Fprivate%2Flist..rkt%29._foldl%29%29
          (lambda (col-idx mat_i-1)
            (matrix* (nullifying-matrix augmented-mat-num-rows
                                        col-idx
                                        (submat-col-vector mat_i-1 col-idx))
                     mat_i-1))])
    (map-small-to-zeros
     (foldl elimination-step augmented-mat col-indices))))

;; Computes the solution vector from a matrix MAT-IN-REF in row echelon form
;; using the back substition.
(define (compute-solution mat-in-ref)
  ;; Substition is a list of pairs (var . val).
  ;; Where var is the index of the variable's column.
  (letrec ([empty-sub '()]
           [sub-add (lambda (sub var val)
                      (cons (cons var val) sub))]
           ;; Given VAR is always in the SUB, the first condition should never be satisfied.
           [sub-var (lambda (sub var)
                      (cond [(null? sub) (error "Logic error: Var not in sub.")]
                            [(equal? var (car (car sub))) (cdr (car sub))]
                            [else (sub-var (cdr sub) var)]))]
                        
           [sub-vars (lambda (sub coeffs first-var)
                       (if (null? coeffs)
                           '()
                           (cons (* (car coeffs)
                                    (sub-var sub first-var))
                                 (sub-vars sub (cdr coeffs) (+ first-var 1)))))]
           
           [solve-row (lambda (row-idx sub)
                        (let* ([equation-row (drop
                                              (matrix->list (matrix-row mat-in-ref row-idx))
                                              row-idx)]
                               [equation-left-side (drop-right equation-row 1)]
                               [equation-right-side (last equation-row)]
                               [var-coeff (car equation-left-side)]
                               [solved-vars-coeffs (cdr equation-left-side)])
                          (sub-add sub
                                   row-idx
                                   (/ (- equation-right-side
                                         (sum (sub-vars sub
                                                        solved-vars-coeffs
                                                        (+ row-idx 1))))
                                      var-coeff))))]
           [compute-substition (lambda ()
                                 (foldr solve-row
                                        empty-sub
                                        (range 0 (- (matrix-num-rows mat-in-ref) 1))))])
    
    (vector (map cdr (compute-substition)))))
  
;; Assumes that A is a square matrix.
;; Solves the system only if it has exactly one solution, otherwise the result is #<void>.
(define (householder-solve mat-A vec-b)
  (when (exactly-one-solution-p mat-A vec-b)
    (compute-solution
     (householder-eliminate (augmented-matrix mat-A vec-b)))))

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;;;
;;; Example
;;;
;;; Hladík - Lineární Algebra - Příklad 2.11
;;;

(printf "Example ---------------------------------------------------------------------------\n\n")

(printf "Matrix A\n")
(define mat-A (matrix  ([1 2 3]
                        [1 1 2]
                        [3 1 3])))
mat-A

(printf "Vector b\n")
(define vec-b (vector (list 32 21 35)))
vec-b

(printf "Solve the system using Householder matrices\n")
(householder-solve mat-A vec-b)

(printf "\n")