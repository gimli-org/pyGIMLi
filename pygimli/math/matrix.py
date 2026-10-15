#!/usr/bin/env python3
"""Some special and useful matrices."""

import numpy as np

import pygimli as pg
import pygimli.core as pgcore

from pygimli.core import MatrixBase

from pygimli.core.matrix import (
    asCSC,
    asCSR,
    asCOO,
    asSparseMapMatrix,
    asSparseMatrix,
    asArray,
    sparseMatrix2Array,
    reduceEntries,
    removeEntries,
)

IdentityMatrix = pgcore.IdentityMatrix
Matrix = pgcore.RMatrix
SparseMatrix = pgcore.RSparseMatrix
SparseMapMatrix = pgcore.RSparseMapMatrix
BlockMatrix = pgcore.RBlockMatrix
CMatrix = pgcore.CMatrix
CSparseMatrix = pgcore.CSparseMatrix
CSparseMapMatrix = pgcore.CSparseMapMatrix


class MultMatrix(MatrixBase):
    """Base Matrix class for all matrix types holding a matrix."""

    def __init__(self, A, verbose=False):
        self._A = None
        self.ndim = 2
        super().__init__(verbose)
        self.A = A

    @property
    def A(self):
        """Return underlying matrix."""
        return self._A

    @A.setter
    def A(self, A):
        """Set underlying matrix and resize accordingly."""
        self._A = A
        self.ndim = self._A.ndim
        self.resize(self._A.rows(), self._A.cols())

    def save(self, filename):
        """Save it to be used in inversion with dosave flag."""
        pass


class ScaledMatrix(MultMatrix):
    """Super-simple matrix with scaling factor B=A*s."""

    def __init__(self, A, scale=1.0, verbose=False):
        """Initialise scaled matrix B = A * scale.

        Parameters
        ----------
        A : MatrixBase
            Underlying matrix.
        scale : float
            Scalar multiplier applied to every matrix-vector product.
        verbose : bool
            Enable verbose output.
        """
        self._scale = scale
        super().__init__(A, verbose)

    def mult(self, x):
        """Multiplication from right-hand-side (A.T*x)."""
        return self.A.mult(x) * self._scale

    def transMult(self, x):
        """Multiplication from right-hand-side (A*x)."""
        return self.A.transMult(x) * self._scale


class TransposedMatrix(MatrixBase):
    """Wrapper for transposed matrix (of any kind)."""

    def __init__(self, A, verbose=False):
        """Initialise a transposed view of *A*.

        Parameters
        ----------
        A : MatrixBase
            Underlying matrix to transpose.
        verbose : bool
            Enable verbose output.
        """
        self._A = A
        super().__init__(self._A.cols(), self._A.rows(), verbose)

    def mult(self, x):
        """Multiplication from right-hand-side (A.T*x)."""
        return self._A.transMult(x)

    def transMult(self, x):
        """Multiplication from right-hand-side (A*x)."""
        return self._A.mult(x)


class SquaredMatrix(MatrixBase):
    """Wrapper for squared (least-squares) matrix A^T*A (of any kind)."""

    def __init__(self, A, verbose=False):
        """Initialise the A^T*A matrix product.

        Parameters
        ----------
        A : MatrixBase
            Underlying matrix.
        verbose : bool
            Enable verbose output.
        """
        self._A = A
        super().__init__(self._A.cols(), self._A.cols(), verbose)

    def mult(self, x):
        """Multiplication from right-hand-side (A.T*A*x)."""
        return self._A.transMult(self._A.mult(x))

    def transMult(self, x):
        """Multiplication from right-hand-side ((A^T*A)^T*x)."""
        return self._A.transMult(self._A.mult(x))


class SquaredTransposeMatrix(MatrixBase):
    """Wrapper for squared (least-squares) matrix A*A^T (of any kind)."""

    def __init__(self, A, verbose=False):
        """Initialise the A*A^T matrix product.

        Parameters
        ----------
        A : MatrixBase
            Underlying matrix.
        verbose : bool
            Enable verbose output.
        """
        self._A = A
        super().__init__(self._A.rows(), self._A.rows(), verbose)

    def mult(self, x):
        """Multiplication from right-hand-side (A.T*A*x)."""
        return self._A.mult(self._A.transMult(x))

    def transMult(self, x):
        """Multiplication from right-hand-side ((A^T*A)^T*x)."""
        return self._A.mult(self._A.transMult(x))


class RealNumpyMatrix(MatrixBase):
    """Matrix Wrapper for for ndarrays, providing syntax for pygimli c++ core.

    Holds reference to a real matrix, providing the correct
    multiplication algorithms for the pygimli inversion process.
    """

    def __init__(self, mat, copy=False):
        """Initialise the real numpy matrix wrapper.

        Parameters
        ----------
        mat : str or numpy.ndarray
            Either a file path (loaded with ``np.load``) or a 2-D array.
        copy : bool
            If True, store a deep copy of *mat*.
        """
        self.ndim = 2

        # print('real Matrix')
        if isinstance(mat, str):
            self.M = np.load(mat)
        else:
            if copy is True:
                self.M = np.copy(mat)
            else:
                self.M = mat

        super().__init__(
            np.shape(self.M)[0], np.shape(self.M)[1], verbose=False
        )

    def __repr__(self):
        """Return string representation of the matrix."""
        return self.M.__repr__()

    def save(self, name):
        """Save the content of this matrix."""
        np.save(name, self.M)

    def mult(self, vector):
        """Multiplication from right-hand side."""
        return self.M.dot(vector)

    def transMult(self, vector):
        """Multiplication from left-hand side."""
        return np.dot(vector, self.M)


def ComplexNumpyMatrix(mat, copy=False):
    """Return numpy matrix with real and imaginary parts stacked vertically."""
    return RealNumpyMatrix(np.row_stack([mat.real, mat.imag]), copy=copy)


def NumpyMatrix(mat, copy=False):
    """Return numpy-based pyGIMLi matrix (real or complex)."""
    if isinstance(mat, str):
        mat = np.load(mat)

    if isinstance(mat[0][0], complex):
        return ComplexNumpyMatrix(mat, copy=copy)
    else:
        return RealNumpyMatrix(mat, copy=copy)


class MultLeftMatrix(MultMatrix):
    """Matrix consisting of actual RMatrix and lef-side vector."""

    def __init__(self, A, left, verbose=False):
        """Initialize by saving matrix and vector."""
        if A.rows() != len(left):
            raise ValueError("Matrix columns do not fit vector length!")
        super().__init__(A, verbose)

        self._l = left

    @property
    def l(self):  # noqa: E743  better use left and right instead?
        """Return the left-side scaling vector."""
        return self._l

    @l.setter
    def r(self, l):
        """Set the left-side scaling vector."""
        self._l = l

    def mult(self, x):
        """Multiplication from right-hand-side (dot product A*x)."""
        return self.A.mult(x) * self.l

    def transMult(self, x):
        """Multiplication from right-hand-side (dot product A.T * x)."""
        return self.A.transMult(x * self.l)


LMultRMatrix = MultLeftMatrix  # alias for backward compatibility


class MultRightMatrix(MultMatrix):
    """Some Matrix, multiplied with a right hand side vector r."""

    def __init__(self, A, r=None, verbose=False):
        """Initialise M = A * diag(r).

        Parameters
        ----------
        A : MatrixBase
            Underlying matrix.
        r : pg.Vector or None
            Right-side scaling vector; defaults to ones.
        verbose : bool
            Enable verbose output.
        """
        super().__init__(A, verbose)

        if r is None:
            self._r = pgcore.RVector(self.cols(), 1.0)
        else:
            self._r = r

    @property
    def r(self):
        """Return the right-side scaling vector."""
        return self._r

    @r.setter
    def r(self, r):
        """Set the right-side scaling vector."""
        self._r = r

    def mult(self, x):
        """Return M*x = A*(r*x)."""
        if (
            hasattr(x, "__len__")
            and hasattr(self.r, "__len__")
            and len(x) != len(self.r)
        ):
            # assuming A was complex
            # warn('need to double x')
            # print('mult:', self.A.rows(), " x " , self.A.cols(),
            #        'x:', len(x), 'r:', len(self.r))
            # print(self.perm)
            return self.A.mult(x[self.perm] * self.r)
            # return self.A.mult(pgcore.cat(x, x) * self.r)
        return self.A.mult(x * self.r)

    def transMult(self, x):
        """Return M.T*x=(A.T*x)*r."""
        # print('transmult', self.A.rows(), " x " , self.A.cols(), x, self.r, )
        return self.A.transMult(x) * self.r


RMultRMatrix = MultRightMatrix  # alias for backward compatibility


class MultLeftRightMatrix(MultMatrix):
    """Matrix consisting of actual RMatrix and left-hand-side vector."""

    def __init__(self, A, left, right, verbose=False):
        """Initialize matrix by matrix and vectors.

        Parameters
        ----------
        A : pg.matrix.MatrixBase derived matrix
            main matrix
        left, right : pg.Vector
            left and right side vectors to weight individual rows & columns
        """
        if A.cols() != len(right):
            raise IndexError(
                "Matrix columns don't fit right vector length!",
                A.cols(),
                len(right),
            )
        if A.rows() != len(left):
            raise IndexError(
                "Matrix rows don't fit left vector length!", A.rows(), len(left)
            )

        super().__init__(A, verbose)
        self._r = right
        self._l = left

    @property
    def l(self):  # noqa: E743  compatible attribute name
        """Return the left-side scaling vector."""
        return self._l

    @l.setter
    def l(self, l):  # noqa: E743  compatible attribute name
        """Set left-side scaling vector."""
        if self.A.rows() != len(l):
            raise ValueError(
                "Left side length does not fit Matrix rows",
                self.A.rows(),
                len(l),
            )
        self._l = l

    @property
    def r(self):
        """Return the right-side scaling vector."""
        return self._r

    @r.setter
    def r(self, r):
        """Set right-side scaling vector."""
        if self.A.cols() != len(r):
            raise ValueError(
                "Right-side length does not fit Matrix cols",
                self.A.cols(),
                len(r),
            )
        self._r = r

    def mult(self, x):
        """Multiplication from right-hand-side (dot product A*x)."""
        return self.A.mult(x * self._r) * self._l

    def transMult(self, x):
        """Multiplication from right-hand-side (dot product A.T*x)."""
        return self.A.transMult(x * self._l) * self._r


LRMultRMatrix = MultLeftRightMatrix  # alias for backward compatibility


class Add2Matrix(MatrixBase):
    """Matrix by addition of two matrices implicitly.

    The matrix holds two matrices and distributes multiplication in 2 parts

    M = A + B
    M * x = A * x + B * x
    M.T * y = B^T * y + A.T^*y
    """

    def __init__(self, A, B):
        """Initialize matrix.

        Parameters
        ----------
        A, B : any Matrix derived from pg.core.MatrixBase
            submatrices to be multiplied (A/B.cols() and rows() need to match)
        """
        self.A = A
        self.B = B
        if A.rows() != B.rows() or A.cols() != B.cols():
            raise ValueError("Matrix dimensions do not match!")

        super().__init__(self.A.rows(), self.A.cols(), verbose=False)

    def mult(self, x):
        """Return M*x = A*(r*x)."""
        return self.A.mult(x) + self.B.mult(x)

    def transMult(self, x):
        """Return M.T*x=(A.T*x)*r."""
        return self.A.transMult(x) + self.B.transMult(x)


class Mult2Matrix(MatrixBase):
    """Matrix by multiplication of two matrices implicitly.

    The matrix holds two matrices and distributes multiplication in 2 parts

        M = A * B
        M * x = A * (B*x)
        M.T * y = B^T * (A.T^*y) = (y^T * A * B)^T
    """

    def __init__(self, A, B):
        """Initialize matrix.

        Parameters
        ----------
        A, B : any Matrix derived from pg.core.MatrixBase
            submatrices to be multiplied (A.cols() must equal B.rows())
        """
        self.A = A
        self.B = B
        if A.cols() != B.rows():
            raise ValueError("Matrix dimensions do not match!")

        super().__init__(self.A.rows(), self.B.cols(), verbose=True)

    def mult(self, x):
        """Return M*x = A*(B*x)."""
        return self.A.mult(self.B.mult(x))

    def transMult(self, x):
        """Return M.T*x=(A.T*x)*B."""
        return self.B.transMult(self.A.transMult(x))


class DiagonalMatrix(MatrixBase):
    """Square matrix with a vector on the main diagonal."""

    def __init__(self, d):
        """Initialize matrix.

        Parameters
        ----------
        d : Vector
            vector holding diagonal elements
        """
        self.d = d
        super().__init__(len(self.d), len(self.d), verbose=False)

    def mult(self, x):
        """Return M*x = d*x (element-wise)."""
        return x * self.d

    def transMult(self, x):
        """Return M.T*x = M*x."""
        return x * self.d


@pg.cache
def createCm05(A):
    """Globally cached helper function to create Cm05Matrix."""
    return pg.matrix.Cm05Matrix(A, verbose=True)


class Cm05Matrix(MatrixBase):
    """Matrix implicitly representing the inverse square-root."""

    def __init__(self, A, trsh=1e-4, verbose=False):
        """Initialize by storing matrix and vector.

        Parameters
        ----------
        A : ndarray
            numpy type (full) matrix
        """
        super().__init__(verbose)
        self._mul = None
        self._trsh = trsh

        if isinstance(A, str):
            self.load(A)
        else:
            import scipy
            from packaging import version

            if A.shape[0] != A.shape[1]:  # rows/cols for pgcore matrix
                raise ValueError("Matrix must by square (and symmetric)!")

            if verbose:
                pg.tic(key="init cm05")

            eigkw = {}
            trsh = self._trsh
            if version.parse(scipy.__version__) >= version.parse("1.5"):
                eigkw["subset_by_value"] = [trsh, np.inf]
                eigkw["driver"] = "evr"
                self.ew, self.EV = scipy.linalg.eigh(A, **eigkw)
            else:
                self.ew, self.EV = scipy.linalg.eigh(A)
                self.EV = self.EV[:, self.ew > trsh]
                self.ew = self.ew[self.ew > trsh]

            self.resize(len(self.ew), len(self.ew))

            if verbose:
                pg.info(
                    "(C) Time for eigenvalue decomposition {:.1f}s".format(
                        pg.dur(key="init cm05")
                    )
                )

    @property
    def mul(self):
        """Scaling vector for A**(-0.5), 1/sqrt(eigenvalues)."""
        if self._mul is None:
            self._mul = np.sqrt(1.0 / self.ew)
        return self._mul

    def save(self, fileName):
        """Save the content of this matrix.

        Used for caching until pickling is possible for this class
        """
        np.save(fileName, dict(ew=self.ew, EV=self.EV), allow_pickle=True)

    def load(self, fileName):
        """Load the content of this matrix.

        Used for caching until pickling is possible for this class
        """
        d = np.load(fileName + ".npy", allow_pickle=True).tolist()
        self.ew = d["ew"]
        self.EV = d["EV"]
        self.resize(len(self.ew), len(self.ew))

    def mult(self, x):
        """Multiplication from right-hand side (dot product)."""
        return self.EV.dot(np.dot(np.transpose(x), self.EV).T * self.mul)

    def transMult(self, x):
        """Multiplication from right-hand side (dot product)."""
        return self.mult(x)  # matrix is symmetric by definition


class RepeatVMatrix(BlockMatrix):
    """Matrix repeating a base matrix N times vertically. Only A is stored.

    M = | A |
        | A |
        | A |
    """

    def __init__(self, A, num):
        """Init matrix by specify matrix and number of repetitions.

        Parameters
        ----------
        A : pg.MatrixBase (or derived)
            matrix for constraining a single frame (e.g. 1st order smoothness)
        num : int
            number of repetitions
        """
        super().__init__()
        self.A_ = A
        self.Aid = self.addMatrix(self.A_)
        nr = 0
        for _ in range(num):
            self.addMatrixEntry(self.Aid, nr, 0)
            nr += A.rows()

        self.recalcMatrixSize()


class RepeatHMatrix(BlockMatrix):
    """Matrix repeating a base matrix N times horizontally. Only A is stored.

    M = [ A A A ]
    """

    def __init__(self, A, num):
        """Init matrix by specify matrix and number of repetitions.

        Parameters
        ----------
        A : pg.MatrixBase (or derived)
            matrix for constraining a single frame (e.g. 1st order smoothness)
        num : int
            number of repetitions
        """
        super().__init__()
        self.A_ = A
        self.Aid = self.addMatrix(self.A_)
        nc = 0
        for _ in range(num):
            self.addMatrixEntry(self.Aid, 0, nc)
            nc += A.cols()

        self.recalcMatrixSize()


class RepeatDMatrix(BlockMatrix):
    """Matrix repeating a base matrix N times diagonally. Only A is stored.

    M = | A     |
        |   A   |
        |     A |
    """

    def __init__(self, A, num):
        """Init matrix by specify matrix and number of repetitions.

        Parameters
        ----------
        A : pg.MatrixBase (or derived)
            matrix for constraining a single frame (e.g. 1st order smoothness)
        num : int
            number of repetitions
        """
        super().__init__()
        self.A_ = A
        self.Aid = self.addMatrix(self.A_)
        nc = 0
        nr = 0
        for _ in range(num):
            self.addMatrixEntry(self.Aid, nr, nc)
            nc += A.cols()
            nr += A.rows()

        self.recalcMatrixSize()


class FrameConstraintMatrix(RepeatDMatrix):
    """Matrix constraining meshes inside and between frames of same mesh.

    M = |  A        |
        |     A     |
        |        A  |
        | -I +I     |
        |    -I +I  |
    """

    def __init__(self, A, num, scale=1.0):
        """Init matrix by specifying number of frames.

        Parameters
        ----------
        A : pg.MatrixBase (or derived)
            matrix for constraining a single frame (e.g. 1st order smoothness)
        num : int
            number of frames
        scale : float | iterable of size num - 1
        """
        super().__init__(A, num)
        self.nm = A.cols()  # model parameter per frame
        self.nb = A.rows()  # boundaries per frame
        if isinstance(scale, float):
            self.Iminus_ = pgcore.IdentityMatrix(self.nm, val=-float(scale))
            self.Iplus_ = pgcore.IdentityMatrix(self.nm, val=float(scale))
            self.Im = self.addMatrix(self.Iminus_)
            self.Ip = self.addMatrix(self.Iplus_)
            nc = self.rows()
            for i in range(num - 1):
                self.addMatrixEntry(self.Im, nc, i * self.nm)
                self.addMatrixEntry(self.Ip, nc, (i + 1) * self.nm)
                nc += self.nm
        elif hasattr(scale, "__iter__"):
            if len(scale) != self.nm - 1:
                raise ValueError("scaling vector length != num-1")
            self.diag_ = np.repeat(scale, self.nm)
            self.Iminus_ = pg.matrix.DiagonalMatrix(-self.diag_)
            self.Iplus_ = pg.matrix.DiagonalMatrix(self.diag_)
            nc = self.rows()
            self.addMatrix(self.Iminus_, nc, 0)
            self.addMatrix(self.Iplus_, nc, self.nm)
        else:
            raise TypeError("Could not use scale")

        self.recalcMatrixSize()


class NDMatrix(pgcore.BlockMatrix):
    """Diagonal block (block-Jacobi) matrix ."""

    def __init__(self, num, nrows, ncols):
        """Initialise a block-diagonal matrix of identical sub-block dimensions.

        Parameters
        ----------
        num : int
            Number of diagonal blocks.
        nrows : int
            Number of rows per block.
        ncols : int
            Number of columns per block.
        """
        super().__init__()
        self.Ji = []
        for i in range(num):
            self.Ji.append(pgcore.Matrix())
            self.Ji[-1].resize(nrows, ncols)
            n = self.addMatrix(self.Ji[-1])
            self.addMatrixEntry(n, nrows * i, ncols * i)

        self.recalcMatrixSize()


class KroneckerMatrix(MatrixBase):
    """Memory-saving implementation of Kronecker matrix.

    The Kronecker matrix consists of repetitions of an inner
    matrix I, multiplied with elements of an outer matrix O.
        | O_11 I  O_12 I ... ]
    A = | O_21 I  O_22 I
        | ...
    """

    def __init__(self, outer, inner, verbose=False):
        """Initialize with outer and inner matrix."""
        super().__init__(verbose)
        self._I = inner
        self._O = outer
        self.ni = inner.rows()
        self.no = outer.rows()
        self.mi = inner.cols()
        self.mo = outer.cols()
        self.resize(
            self._I.rows() * self._O.rows(), self._I.cols() * self._O.cols()
        )

    def mult(self, x):
        """Multiplication from right-hand-side (A.T*x)."""
        xx = np.reshape(x, [self.mo, self.mi])
        yy = np.zeros([self.no, self.ni])
        for i, xi in enumerate(xx):
            Ixi = self._I.mult(xi)
            for j in range(self.no):
                yy[j] += Ixi * self._O[j, i]

        return yy.ravel()

    def transMult(self, x):
        """Multiplication from right-hand-side (A*x)."""
        xx = np.reshape(x, [self.no, self.ni])
        yy = np.zeros([self.mo, self.mi])
        for i, xi in enumerate(xx):
            Ixi = self._I.transMult(xi)
            for j in range(self.mo):
                yy[j] += Ixi * self._O[i, j]

        return yy.ravel()


class GeostatisticConstraintsMatrix(MatrixBase):
    """Geostatistic constraints matrix.

    Uses geostatistical operators described by Jordi et al. (2018),
    however corrects for the remaining non-smooth (damping) part by
    correcting for the spur of the inverse root matrix.

    Jordi, C., Doetsch, J., Günther, T., Schmelzbach, C. & Robertsson, J.O.A.
    (2018): Geostatistical regularisation operators for geophysical inverse
    problems on irregular meshes. Geoph. J. Int. 213, 1374-1386,
    doi:10.1093/gji/ggy055.
    """

    def __init__(self, CM=None, mesh=None, **kwargs):
        """Initialize by computing the covariance matrix & its inverse root.

        Parameters
        ----------
        CM : pg.Matrix or pg.SparseMapMatrix
            covariance matrix, if not given, use mesh and I
        mesh : pg.Mesh
            mesh of which the cell midpoints are used for covariance
        I : float | iterable of floats
            axis correlation length (isotropic) or lengths (anisotropic)
        dip : float [0]
            angle of main axis corresponding to I[0] (2D) or I[0]&I[1] (3D)
        strike : float [0]
            angle of main axis corresponding to I[0] versus I[1] (3D)
        withRef : bool [False]
            neglect spur (reference model effect) that is otherwise corrected
        """
        super().__init__(kwargs.pop("verbose", False))
        self.withRef = kwargs.pop("withRef", False)
        self._spur = None
        self._Cm05 = None

        if isinstance(CM, str):
            self.load(CM)
        else:
            from pygimli.utils.geostatistics import covarianceMatrix

            if isinstance(CM, pgcore.Mesh):
                CM = covarianceMatrix(CM, **kwargs)
            elif CM is None and mesh is not None:
                CM = covarianceMatrix(mesh, **kwargs)
            else:
                pg.critical("Give either CM or mesh")

            self.Cm05 = createCm05(CM)

    def __repr__(self):
        """Return string representation of the matrix."""
        return (
            "Geostatistical constraints matrix of size "
            + f"{self.rows():d}x{self.cols():d} "
            + f"using {len(self.Cm05.ew):d} eigenvalues"
        )

    @property
    def Cm05(self):
        """Return Cm05 matrix."""
        return self._Cm05

    @Cm05.setter
    def Cm05(self, c):
        """Set Cm05 matrix and resize accordingly."""
        self._Cm05 = c
        self.resize(self.nModel, self.nModel)

    @property
    def spur(self):
        """Return spur vector correcting for reference model effect."""
        if self._spur is None:
            if self.withRef is True:
                self._spur = np.zeros(self.rows())
            else:
                self._spur = self.Cm05 * pgcore.RVector(self.rows(), 1.0)
        return self._spur

    @property
    def nModel(self):
        """Return number of model parameters (size of Cm05)."""
        return self.Cm05.EV.shape[0] if hasattr(self.Cm05, "EV") else 0

    def save(self, fileName):
        """Save content of this matrix.

        Used for caching until pickling is possible for this class
        """
        self.Cm05.save(fileName + "-Cm05")
        np.save(
            fileName,
            dict(
                verbose=self.verbose(),
                withRef=self.withRef,
                Cm05=fileName + "-Cm05",
            ),
            allow_pickle=True,
        )

    def load(self, fileName):
        """Load the content of this matrix.

        Used for caching until pickling is possible for this class
        """
        d = np.load(fileName + ".npy", allow_pickle=True).tolist()
        self.setVerbose(
            d["verbose"],
        )
        self.withRef = d["withRef"]
        # self.Cm05 = Cm05Matrix(d['Cm05'])

    def mult(self, x):
        """Multiplication from right-hand side (A.T*x)."""
        return self.Cm05.mult(x) - self.spur * x

    def transMult(self, x):
        """Multiplication from left-hand side (A*x)."""
        return self.Cm05.transMult(x) - self.spur * x

    # 231017 not longer virtual cols and rows .. use self.resize() for this
    # comment will be removed in 2.0
    #
    # def cols(self):
    #     return self.nModel
    # 231017 not longer virtual cols and rows .. use self.resize() for this
    # comment will be removed in 2.0
    #
    # def rows(self):
    #     return self.nModel

    def clear(self):
        """Reset the Jacobian to an empty state."""
        self._Cm05 = None
        self._spur = None
        self.resize(0, 0)


class FOPJacobian(MatrixBase):
    """Return Jacobian operator for pyGIMLi(emg3d)."""

    def __init__(self, fop):
        # define self.data and self.parameterCount()
        super().__init__(len(self.fop.data), self.fop.parameterCount())
        self.fop = fop

    def mult(self, x):
        """Multiply the Jacobian with a vector, Jx."""
        return self.Sx(x)

    def transMult(self, y):
        """Multiply  Jacobian transposed with a vector, Jᵀy."""
        return self.STy(y)

    def save(self, *args):
        """There is no save for this pseudo-Jacobian."""
        raise NotImplementedError("Cannot save FOPJacobian.")


# Matrix generators


def hstack(mats):
    """Syntactic sugar function to horizontally stacked matrix.

    Parameters
    ----------
    mats : iterable
        list of matrices (any pyGIMLi matrix)

    Returns
    -------
    mat : :gimliapi:`GIMLI::Blockmatrix`
        pyGIMLi block matrix

    Examples
    --------
    >>> import pygimli as pg
    >>> A = pg.Matrix(4, 3)
    >>> B = pg.Matrix(4, 2)
    >>> H = pg.matrix.hstack([A, B])
    >>> ax, _ = pg.show(H)
    >>> print(H)
    BlockMatrix of size 4 x 5 consisting of 2 submatrices.
    """
    if np.any(np.diff([m.rows() for m in mats])):
        raise ValueError("Matrix row numbers do not match!")
    A = pgcore.BlockMatrix()
    icol = 0
    for mat in mats:
        A.addMatrix(mat, 0, icol)
        icol += mat.cols()

    A.recalcMatrixSize()
    return A


def vstack(mats):
    """Syntactic sugar function to vertically stacked matrix.

    Parameters
    ----------
    mats : iterable
        list of matrices (any pyGIMLi matrix)

    Returns
    -------
    mat : :gimliapi:`GIMLI::Blockmatrix`
        pyGIMLi block matrix

    Examples
    --------
    >>> import pygimli as pg
    >>> A = pg.Matrix(3, 4)
    >>> B = pg.Matrix(2, 4)
    >>> V = pg.matrix.vstack([A, B])
    >>> ax, _ = pg.show(V)
    >>> print(V)
    BlockMatrix of size 5 x 4 consisting of 2 submatrices.
    """
    if np.any(np.diff([m.cols() for m in mats])):
        raise ValueError("Matrix column numbers do not match!")
    A = pgcore.BlockMatrix()
    irow = 0
    for mat in mats:
        A.addMatrix(mat, irow, 0)
        irow += mat.rows()

    A.recalcMatrixSize()
    return A


def dstack(mats):
    """Syntactic sugar function to diagonally stacked matrix.

    Parameters
    ----------
    mats : iterable
        list of matrices (any pyGIMLi matrix)

    Returns
    -------
    mat : :gimliapi:`GIMLI::Blockmatrix`
        pyGIMLi block matrix

    Examples
    --------
    >>> import pygimli as pg
    >>> A = pg.Matrix(2, 3)
    >>> B = pg.Matrix(4, 5)
    >>> D = pg.matrix.dstack([A, B])
    >>> ax, _ = pg.show(D)
    >>> print(D)
    BlockMatrix of size 6 x 8 consisting of 2 submatrices.
    """
    A = pgcore.BlockMatrix()
    irow = 0
    icol = 0
    for mat in mats:
        A.addMatrix(mat, irow, icol)
        irow += mat.rows()
        icol += mat.cols()

    A.recalcMatrixSize()
    return A


def matrixRow(A, n):
    """Return matrix row of arbitrary matrix."""
    if n >= A.rows():
        raise IndexError("number exceeds number of rows in matrix")
    one = pg.Vector(A.rows())
    one[n] = 1.0
    return A.transMult(one)


def matrixColumn(A, n):
    """Return matrix column of arbitrary matrix."""
    if n >= A.cols():
        raise IndexError("number exceeds number of columns in matrix")
    one = pg.Vector(A.cols())
    one[n] = 1.0
    return A.mult(one)


def complexMatrix(Re, Im, scaleR=1.0, scaleI=1.0):
    """Create a complex-valued matrix from two real-valued ones."""
    if Re.cols() != Im.cols():
        raise ValueError("Number of columns need to match")
    if Re.rows() != Im.rows():
        raise ValueError("Number of rows need to match")
    if isinstance(Re, SparseMapMatrix) and isinstance(Im, SparseMapMatrix):
        if not (Re.vecColPtr() == Im.vecColPtr()):
            raise ValueError("sparsity structure differs")
        if not (Re.vecRowIdx() == Im.vecRowIdx()):
            raise ValueError("sparsity structure differs")
        return pg.core.CSparseMatrix(
            Re.vecColPtr(),
            Re.vecRowIdx(),
            pg.core.toComplex(Re.vecVals() * scaleR, Im.vecVals() * scaleI),
        )
    else:
        raise NotImplementedError("Only SparseMapMatrix supported so far.")


def complex2RealMatrix(Re, Im, scale=1, symm=False):
    """Return real-valued matrix representing complex matrix.

    C = |   R -sI |
        | +sI   R |

    with s being a scaling factor (e.g. frequency)

    so that C * [xR; xI] = [R*xR - I*xI; I*xR + R*xI] represents
    multiplication with complex matrix (R + iI) * (xR + i xI).

    Parameters
    ----------
    Re : pg.MatrixBase
        real part of complex matrix
    Im : pg.MatrixBase
        imaginary part of complex matrix
    scale : float
        scaling factor for imaginary part
    symm : bool [False]
        whether to force a symmetric matrix

    C = |   R -sI |
        | -sI  -R |

    Returns
    -------
    B : pg.BlockMatrix
        real-valued block matrix representing complex matrix
    """
    B = pg.BlockMatrix()
    B.ReID = B.addMatrix(Re)
    B.ImID = B.addMatrix(Im)
    B.addMatrixEntry(B.ReID, 0, 0)
    B.addMatrixEntry(B.ImID, 0, Re.rows(), scale=-scale)
    if symm:
        B.addMatrixEntry(B.ReID, Re.rows(), Re.rows(), scale=-1)
        B.addMatrixEntry(B.ImID, Re.rows(), 0, scale=-scale)
    else:
        B.addMatrixEntry(B.ReID, Re.rows(), Re.rows())
        B.addMatrixEntry(B.ImID, Re.rows(), 0, scale=scale)

    B.recalcMatrixSize()
    return B


def concatenateAsCOO(A):
    """Concatenate a list of sparse matrices into sparse.COO format.

    Only if the shapes of A doesn't overlap.

    Parameters
    ----------
    A : iterable
        List of sparse matrices.
    """
    from scipy import sparse

    for i, Ai in enumerate(A):
        x = pg.matrix.asCOO(Ai)
        if i == 0:
            d = x.data
            r = x.row
            c = x.col
        else:
            d = np.concatenate((d, x.data))
            r = np.concatenate((r, x.row))
            c = np.concatenate((c, x.col))

    C = sparse.coo_matrix((d, (r, c)))
    return C


if __name__ == "__main__":
    ##C42_Q: is this supposed to be a test??
    Amat = pg.Matrix(3, 4)
    Bmat = TransposedMatrix(Amat)
    xvec = pg.Vector(3, 1.0)
    print(Bmat * xvec)
    yvec = pg.Vector(4, 1.0)
    Cmat = SquaredMatrix(Amat)
    print(Cmat * yvec)
