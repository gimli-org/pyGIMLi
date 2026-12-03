#!/usr/bin/env python
"""Import and extensions of the core Mesh class."""

from math import ceil
import numpy as np
from .core import (
    cat,
    HexahedronShape,
    Line,
    Mesh,
    MeshEntity,
    Node,
    Boundary,
    RVector,
    RMatrix,
    Pos,
    PolygonFace,
    TetrahedronShape,
    TriangleFace,
)

from .logger import error, info, warn, critical, _r
from .base import isR3Array
from ..meshtools import (
    exportPLC,
    extractUpperSurface2dMesh,
    interpolate,
    interpolateAlongCurve,
    mergePLC,
)


### for compatibility
Mesh.createNeighbourInfos = Mesh.createNeighborInfos

Mesh.xmin = Mesh.xMin
Mesh.ymin = Mesh.yMin
Mesh.zmin = Mesh.zMin
Mesh.xmax = Mesh.xMax
Mesh.ymax = Mesh.yMax
Mesh.zmax = Mesh.zMax


def _Mesh__show_(self, *args, **kwargs):
    """Syntactic sugar to pg.show(mesh, *args, **kwargs)."""
    import pygimli as pg

    return pg.show(self, *args, **kwargs)


Mesh.show = _Mesh__show_


def __Mesh_unique_dataKeys(self):
    """Return unique data keys."""
    uniqueNames = {}
    for d in self.dataMap().keys():
        uName = d
        if "_x" in d:
            uName = uName[0 : d.find("_x")]

        if "_y" in d or "_z" in d:
            continue

        if "#" in d:
            uName = uName[0 : d.find("#")]

        if uName not in uniqueNames:
            uniqueNames[uName] = []

        uniqueNames[uName].append(d)
    return uniqueNames


Mesh.dataKeys = __Mesh_unique_dataKeys


def _Mesh_getData_(self):
    """Return mesh data as dictionary.

    The data are returned as a dictionary with the keys as the data names.
    The values are the data values.
    If there are multiple data values
    with the same name, they are returned as a list of arrays.
    """
    ret = {}
    # print(self)
    for k, v in self.dataMap():
        # print(k, v)
        if "_y" in k or "_z" in k:
            continue

        name = k

        if "_x" in name:
            name = k[0 : name.find("_x")]
            v = np.asarray([v, self[name + "_y"], self[name + "_z"]]).T

        if "#" in name:
            name = name[0 : name.find("#")]

            if name not in ret:
                ret[name] = [np.asarray(v)]
            else:
                ret[name].append(np.asarray(v))

            # print('\t', name, ret[name].shape)
        else:
            ret[name] = v

    for k, v in ret.items():
        ret[k] = np.asarray(v)
        # print(k, ret[k].shape)

    return ret


Mesh.dataDict = _Mesh_getData_


def __Mesh_str(self):
    """Return string representation for mesh."""
    st = (
        "Mesh: Nodes: "
        + str(self.nodeCount())
        + " Cells: "
        + str(self.cellCount())
        + " Boundaries: "
        + str(self.boundaryCount())
    )

    if self.secondaryNodeCount() > 0:
        st += " secNodes: " + str(self.secondaryNodeCount())

    if len(list(self.dataMap().keys())) > 0:
        st += "\nMesh contains data:\n"

        data = self.dataDict()
        # uniqueNames = self.dataKeys()

        for d, v in data.items():
            if len(v) > 1:
                st += f"\t{d} :{v.shape}"
            else:
                st += f"\t{d}"

            st += "\n"

        st = st.rstrip(", ")

    return st


Mesh.__repr__ = __Mesh_str


def _Mesh_createNodes_(self, posList):
    """Create nodes for all pos in posList."""
    try:
        return [self.createNode(p) for p in posList]
    except BaseException:
        return [self.createNode(p) for p in np.asarray(posList).T]


Mesh.createNodes = _Mesh_createNodes_


def _Mesh_createCells_(self, cellList, marker=0):
    """Create cells for all cell in cellList."""
    if isinstance(marker, (int, float)):
        marker = np.full(len(cellList), marker)
    if marker.ndim == 2:
        warn("Marker has more than one dimension. Maybe you want to use ")
    marker = np.squeeze(marker)

    try:
        return [
            self.createCell(c, m)
            for c, m in zip(cellList, marker, strict=False)
        ]
    except Exception:
        cellList = np.asarray(cellList).T
        return [
            self.createCell(c, m)
            for c, m in zip(cellList, marker, strict=False)
        ]


Mesh.createCells = _Mesh_createCells_


def _Mesh_createBoundaries_(self, boundaryList, marker=0):
    """Create boundaries for all boundary in boundaryList."""
    if isinstance(marker, (int, float)):
        marker = np.full(len(boundaryList), marker)
    marker = np.squeeze(marker)
    try:
        return [
            self.createBoundary(b, m)
            for b, m in zip(boundaryList, marker, strict=False)
        ]
    except Exception:
        boundaryList = np.asarray(boundaryList).T
        return [
            self.createBoundary(b, m)
            for b, m in zip(boundaryList, marker, strict=False)
        ]


Mesh.createBoundaries = _Mesh_createBoundaries_


def _addPLCs_(self, other):
    """Add another mesh or a list of points as a new PLC."""
    if isR3Array(other):
        m = Mesh(dim=self.dim(), isGeometry=True)
        m.createNodes(other)
        other = m

    if self.isGeometry() and other.isGeometry():
        return mergePLC([self, other])
    else:
        error("Addition is only supported for PLCs, i.e. mesh's without cells.")


Mesh.__add__ = _addPLCs_


def __MeshEntity_str(self):
    """Return string representation for mesh entity."""
    s = self.__repr__()
    s += (
        "\tID: "
        + str(self.id())
        + ", Marker: "
        + str(self.marker())
        + ", Size: "
        + str(self.size())
        + "\n"
    )

    if isinstance(self, PolygonFace) and len(self.nodes()) > 5:
        s += "\t" + str(self.nodeCount()) + " Nodes.\n"
    else:
        for n in self.nodes():
            s += "\t" + str(n.id()) + " " + str(n.pos()) + "\n"
    return s


MeshEntity.__str__ = __MeshEntity_str


def __Node_str(self):
    """Return string representation for node."""
    s = "\tID: " + str(self.id()) + ", Marker: " + str(self.marker())
    s += "\t" + str(self.pos()) + "\n"
    return s


Node.__repr__ = __Node_str


def __Mesh_setVal(self, key, val):
    """Index access to the mesh data.

    Multiple arrays via matrix will be saved too.
    """

    def _matchSize(val, v=None):
        _v = v if v is not None else val.values

        if (
            len(_v) == self.nodeCount()
            or len(_v) == self.cellCount()
            or len(_v) == self.boundaryCount()
        ):
            return _v
        else:
            return interpolate(val.mesh, _v.T, self.positions()).T
            # FIXME
            # return np.asarray(val.qpInterpolationMatrix(self.positions())*_v)

    ## find values from special objects
    # _r(type(val), hasattr(val, 'history'))

    if hasattr(val, "history") and hasattr(val, "values"):
        # print(key, 'history:', len(val.history), len(val.values))

        # print(val.history[0].shape)
        # print(_matchSize(val, val.history[0]).shape)

        v = [_matchSize(val, _v) for _v in val.history]
        v.append(_matchSize(val))
        val = v
        # print(np.asarray(v).shape)
        # print(_matchSize(val).shape)

        # val = np.asarray(v).shape
        # print(len(val), val[0].shape)
        # print(key, len(val), isR3Array(val))
    elif hasattr(val, "values"):
        _r(key, val.shape)
        val = _matchSize(val)
        # .eval(mesh.positions())

    if isinstance(val, (float, int)):  # single value
        val = RVector(self.cellCount(), val)
    # print(key, len(val), isR3Array(val))

    if isR3Array(val):
        return self.addData(key, val)

    if (
        (isinstance(val, list) and len(val) > 0)
        and isinstance(val[0], (RVector, RMatrix, np.ndarray))
        or (isinstance(val, np.ndarray) and (val.ndim == 2 or val.ndim == 3))
    ):
        maxDigit = ceil(np.log10(len(val)))

        for i, v in enumerate(val):
            self.addData(f"{key}#{str(i).zfill(maxDigit)}", np.asarray(v))
    else:
        try:
            if key == "marker":
                self.setCellMarkers(val)
            else:
                self.addData(key, val)
        except BaseException as e:
            if isinstance(val, list) and len(val) > 0:
                _r(type(val[0]), val[0].shape)
            if isinstance(val, np.ndarray):
                _r(val.ndim, val.shape)

            raise ValueError(
                f"Could not add data with key {key} of shape {np.shape(val)}"
            ) from e

            # try:
            #     print(val.shape)
            # except:
            #     pass
            # error('Could not add data.')
            return


Mesh.__setitem__ = __Mesh_setVal


def __Mesh_getVal(self, key):
    """Index access to the mesh data."""
    if self.haveData(key):
        return self.data(key)
    else:
        uniqueNames = {}
        for d in self.dataMap().keys():
            # print(d)
            if "_y" in d or "_z" in d:
                continue

            uName = d

            if "_x" in uName:
                uName = uName[0 : uName.find("_x")]
                d1 = self.data(d)
                d2 = self.data(d.replace("_x", "_y"))
                d3 = self.data(d.replace("_x", "_z"))
                dat = np.array([d1, d2, d3]).T
            else:
                dat = self.data(d)

            if "#" in uName:
                uName = uName[0 : uName.find("#")]

            if uName not in uniqueNames:
                uniqueNames[uName] = []

            uniqueNames[uName].append(dat)

        if key in uniqueNames:
            if len(uniqueNames[key]) == 1:
                return uniqueNames[key][0]
            try:
                return np.array(uniqueNames[key])
            except BaseException:
                return uniqueNames[key]

        critical(
            NameError,
            "The mesh does not have the requested data:",
            key,
            ". Available:",
            uniqueNames,
        )


Mesh.__getitem__ = __Mesh_getVal


def _MeshBoundingBox_(self):
    bb = self.boundingBox()
    mi = Pos([bb.min()[i] for i in range(3)])
    ma = Pos([bb.max()[i] for i in range(3)])
    return [mi, ma]


Mesh.bb = _MeshBoundingBox_


def _MeshHoleMarkers_(self):
    """Return list of hole markers."""
    return self.holeMarker()


Mesh.holeMarkers = _MeshHoleMarkers_


def _createSecondaryNodes_(self, n=3, verbose=False):
    """Create `n` equally distributed secondary nodes on the mesh boundaries.

    This is useful to increase the accuracy of travel time calculations.

    Parameters
    ----------
    n : int
        Number of secondary nodes (the default is 3).
    verbose : bool
        Optionally output number of added nodes.

    Returns
    -------
    pg.Mesh
        Copy of the given mesh with secondary nodes.
    """
    self.createNeighborInfos()

    if self.boundary(0).nodeCount() != self.boundary(0).allNodeCount():
        warn("Mesh already contains secondary nodes. Not adding any more.")
    else:
        if self.dim() == 2:
            for b in self.boundaries():
                A = b.node(0).pos()
                B = b.node(1).pos()
                line = Line(A, B)
                for i in range(n):
                    sn = self.createSecondaryNode(line.at((i + 1) / (n + 1)))
                    b.addSecondaryNode(sn)
        elif self.dim() == 3:
            for b in self.boundaries():
                bs = b.shape()
                for sx in range(n):
                    nMax = n
                    if isinstance(b, TriangleFace):
                        nMax = n - sx
                    for sy in range(nMax):
                        if isinstance(b, TriangleFace):
                            pos = bs.xyz(
                                [(sx + 1) / (n + 2), (sy + 1) / (n + 2)]
                            )
                        else:
                            pos = bs.xyz(
                                [(sx + 1) / (n + 1), (sy + 1) / (n + 1)]
                            )

                        sn = self.createSecondaryNode(pos)
                        b.addSecondaryNode(sn)

            for c in self.cells():
                # add secondary nodes to the edges of 3 Entities

                edges = []
                if isinstance(c.shape(), HexahedronShape):
                    #   7------6
                    #  /|     /|
                    # 4------5 |
                    # | 3----|-2
                    # |/     |/
                    # 0------1
                    edges.append([c.shape().node(0), c.shape().node(1)])
                    edges.append([c.shape().node(1), c.shape().node(2)])
                    edges.append([c.shape().node(2), c.shape().node(3)])
                    edges.append([c.shape().node(3), c.shape().node(0)])

                    edges.append([c.shape().node(0), c.shape().node(4)])
                    edges.append([c.shape().node(1), c.shape().node(5)])
                    edges.append([c.shape().node(2), c.shape().node(6)])
                    edges.append([c.shape().node(3), c.shape().node(7)])

                    edges.append([c.shape().node(4), c.shape().node(5)])
                    edges.append([c.shape().node(5), c.shape().node(6)])
                    edges.append([c.shape().node(6), c.shape().node(7)])
                    edges.append([c.shape().node(7), c.shape().node(4)])
                elif isinstance(c.shape(), TetrahedronShape):
                    edges.append([c.shape().node(0), c.shape().node(1)])
                    edges.append([c.shape().node(0), c.shape().node(2)])
                    edges.append([c.shape().node(0), c.shape().node(3)])

                    edges.append([c.shape().node(1), c.shape().node(2)])
                    edges.append([c.shape().node(2), c.shape().node(3)])
                    edges.append([c.shape().node(3), c.shape().node(1)])
                else:
                    print(c)
                    warn("cell type unknown")

                for e in edges:
                    line = Line(e[0].pos(), e[1].pos())
                    for i in range(n):
                        sn = self.createSecondaryNode(
                            line.at((i + 1) / (n + 1)), tol=1e-6
                        )
                        c.addSecondaryNode(sn)
        else:
            warn("Unknown dimension. Don't know what to do.")

    if verbose:
        info(f"Added {self.secondaryNodeCount()} secondary nodes.")


Mesh.createSecondaryNodes = _createSecondaryNodes_


def _createMeshWithSecondaryNodes_(self, n=3, verbose=False):
    m = Mesh(self)
    m.createSecondaryNodes(n, verbose)
    return m


Mesh.createMeshWithSecondaryNodes = _createMeshWithSecondaryNodes_


__Mesh_deform__ = Mesh.deform


def _deform_(self, u, magnify=1.0):
    v = None
    dof = self.nodeCount()
    if hasattr(u, "values"):
        if len(u.values) != self.nodeCount():
            if hasattr(u, "eval"):
                u = u.eval(self.positions())
        else:
            u = u.values

    if hasattr(u, "ndim") and u.ndim == 1:
        v = u
    elif len(u) == self.dim():
        if len(u[0]) == dof:
            if self.dim() == 2:
                v = cat(u[0], u[1])
            elif self.dim() == 3:
                v = cat(cat(u[0], u[1]), u[2])
            else:
                v = u[0]
        else:
            print(self)
            print(len(u), len(u[0]))
            error("Size of displacement does not match mesh nodes size.")

    elif len(u) == self.nodeCount() and u.ndim == 2:
        v = u.reshape(self.nodeCount() * u.shape[1], order="F")

    __Mesh_deform__(self, v, magnify)
    return self


Mesh.deform = _deform_
Mesh.exportPLC = exportPLC


def _Boundary_outside_(self):
    """Is the boundary is on the outside of the mesh."""
    return self.leftCell() is not None and self.rightCell() is None


Boundary.outside = _Boundary_outside_


def __Node_on_boundary(self, outside=True):
    """Is the node is on an boundary (i.e. marker != 0).

    Or is on and outside boundary.
    """
    for b in self.boundSet():
        if outside is True and b.outside():
            return True
        if b.marker() != 0:
            return True
    return False


Node.onBoundary = __Node_on_boundary


def _Mesh_h_(self):
    """Return the maximal node distance for each cell.

    TODO
    ----
        * different name since this is not cell size for p2 cells
    """
    return np.array([c.shape().h() for c in self.cells()])


Mesh.h = _Mesh_h_


def _Mesh_findPaths_(self, bounds):
    """Find paths of connected boundaries.

    Arguments
    ---------
    bounds: [int,]
        List of boundary markers to search for
        connected boundaries.

    Returns
    -------
        List of list of ids of connected nodes
    """
    import pygimli as pg

    if self.boundaryCount() == 0:
        pg.error("No boundaries in mesh.")
        return []

    scipy = pg.optImport("scipy")
    scipy.sparse = pg.optImport("scipy.sparse")

    S = pg.core.SparseMapMatrix()

    for b in bounds:
        # S[b.shape().node(0).id(), b.shape().node(1).id()] = 1
        # S[b.shape().node(1).id(), b.shape().node(0).id()] = 1
        S.addVal(b.shape().node(1).id(), b.shape().node(0).id(), 2.0)
        S.addVal(b.shape().node(0).id(), b.shape().node(1).id(), 1.0)

    S = scipy.sparse.dok_matrix(pg.matrix.asCOO(S))

    paths = []

    def followPath(path, S, rID):
        # print('start', rID)
        row = S[rID]
        while 1:
            cID = list(row.keys())[0][1]
            # print('row', rID, 'col', cID)
            # print('add', cID)
            path.append(cID)
            # try:
            # print('pop-r', (rID, cID))
            del S[(rID, cID)]
            del S[(cID, rID)]

            col = S[:, cID]

            if len(col) == 1:
                rID = list(col.keys())[0][0]
                path.append(rID)
                # print('add', rID)
                # print('pop-c', (rID, cID))
                del S[(rID, cID)]
                del S[(cID, rID)]
                # print('pop-s', (rID, cID))

                row = S[rID]
                if len(row) != 1:
                    break
            else:
                break

    ## first look for single starting
    for i in range(S.shape[0]):
        rID = i
        row = S[rID]

        if len(row) == 1:
            # single starting
            path = []
            paths.append(path)
            # starting node
            path.append(rID)
            followPath(path, S, rID)

    ## remaining are closed
    for i in range(S.shape[0]):
        rID = i
        row = S[rID]

        if len(row) == 2:
            path = []
            paths.append(path)
            # starting node
            path.append(rID)
            followPath(path, S, rID)

    return paths


Mesh.findPaths = _Mesh_findPaths_


def _Mesh_cutBoundary_(self, marker, boundaryMarker=None):
    """Cut the mesh along a given inner boundary.

    Cut the mesh along a given boundary and convert this inner boundary
    to an outer.
    There will be new nodes to cut the connection between neighboring cells.
    The new boundary can have an optional boundaryMarker.

    Restrictions
    ------------
        * 2D p1
        * one connected path at once
        * end node needs to be inside the mesh

    TODO
    ----
        * remove restrictions

    Arguments
    ---------
    mesh: :gimliapi:`GIMLI::Mesh`
        2D
    marker: int
        Marker for the boundary to be cut.
    boundaryMarker: None
        If set to None, boundaryMarker set to marker.

    Example
    -------
    >>> import pygimli as pg
    >>> import pygimli.meshtools as mt
    >>> plc = mt.createCircle(nSegments=24)
    >>> l1 = mt.createLine(start=[0, -1], end=[0, -0.1], boundaryMarker=2)
    >>> l2 = mt.createLine(
    ...     start=[-0.3, 0.25], end=[0.3, 0.25], boundaryMarker=3
    ... )
    >>> mesh = mt.createMesh([plc, l1, l2], area=0.1, quality=32.0)
    >>> fig, axs = pg.plt.subplots(1, 2)
    >>> ax, _ = pg.show(mesh, boundaryMarkers=True, ax=axs[0])
    >>> oldNodeCount = mesh.nodeCount()
    >>> print(mesh)
    Mesh: Nodes: 50 Cells: 74 Boundaries: 123
    >>> mesh.cutBoundary(marker=2, boundaryMarker=4)
    >>> mesh.cutBoundary(marker=3, boundaryMarker=5)
    >>> print(mesh)
    Mesh: Nodes: 54 Cells: 74 Boundaries: 128
    >>> ## just move the new nodes a little to see the cuts
    >>> for n in range(oldNodeCount, mesh.nodeCount()):
    ...     no = mesh.node(n)
    ...     for b in no.boundSet():
    ...         if b.marker() == 4 or b.marker() == 5:
    ...             no.translate(b.norm() * -0.1)
    ...             break
    >>> ax, _ = pg.show(
    ...     mesh,
    ...     data=range(mesh.cellCount()),
    ...     boundaryMarkers=True,
    ...     colorBar=False,
    ...     showMesh=True,
    ...     boundaryProps={"lw": 2},
    ...     ax=axs[1],
    ... )
    >>> for b in mesh.boundaries():
    ...     if b.marker() != 0:
    ...         c = b.center()
    ...         n = b.norm()
    ...         _ = ax.annotate(
    ...             "",
    ...             xytext=(c[0], c[1]),
    ...             xy=((c + n / 30.0)[0], (c + n / 30.0)[1]),
    ...             arrowprops=dict(arrowstyle="-|>", lw=1),
    ...         )
    """
    import pygimli as pg

    if boundaryMarker is None:
        boundaryMarker = marker

    mesh = self

    def replaceNode_(mesh, c, n1, n2, marker, lastC=None):
        if c is None or n1.id() not in c.ids():
            return
        # pg._y('check in cell', c.id(), n1.id(), n2.id())

        toBeReplaced = []
        for i in range(c.boundaryCount()):
            b = c.boundary(i)
            if b is not None and n1.id() in b.ids() and b.marker() != marker:
                # pg._y('\tbound: ', b.id(), ':',
                #         b.node(0).id(), b.node(1).id(), "ma:", b.marker())

                lC = b.leftCell()
                rC = b.rightCell()
                # rcS = None
                # if rC is not None:
                #     rcS = rC.id()
                # lcS = None
                # if lC is not None:
                #     lcS = lC.id()

                # pg._y('\tNeigh: {0} : {1}'.format(lcS, rcS))
                # pg._r("add:", b.id())
                toBeReplaced.append(b)

                if lC != c and lC is not None and lC != lastC:
                    # pg._r("follow up left:", lC.id())
                    replaceNode_(mesh, lC, n1, n2, marker, c)

                if rC != c and rC is not None and rC != lastC:
                    # pg._r("follow up right:", rC.id())
                    replaceNode_(mesh, rC, n1, n2, marker, c)

        for b in toBeReplaced:
            nIds = [n2.id() if n == n1.id() else n for n in b.ids()]
            # pg._r('replace in boundary', b.id(), ':', n1.id(), n2.id())
            b.setNodes(mesh.nodes(nIds))

        # pg._r('replace in cell:', c.id(), ':', n1.id(), n2.id())
        nIds = [n2.id() if n == n1.id() else n for n in c.ids()]
        c.setNodes(mesh.nodes(nIds))

    paths = mesh.findPaths(mesh.findBoundaryByMarker(marker))
    if len(paths) == 0:
        pg.error(f"did not found path for marker: {marker}")

    newNodes = []

    if len(paths[0]) == 0:
        pg.error(f"did not found path for marker: {marker}")

    ## step 1 . fix direction along the path
    for i in range(len(paths[0]) - 1):
        nA1 = mesh.node(paths[0][i])
        nB1 = mesh.node(paths[0][i + 1])
        b = pg.core.findBoundary(nA1, nB1)

        if b.node(0) != nA1:
            b.swapNorm()

        lC = b.leftCell()
        rC = b.rightCell()
        if rC is None or lC is None:
            pg.error("Path is not inside the mesh")
            return

    ## add new nodes and decouple cells along the path
    rightCells = []
    for i in range(len(paths[0]) - 1):
        nA1 = mesh.node(paths[0][i])
        nB1 = mesh.node(paths[0][i + 1])
        b = pg.core.findBoundary(nA1, nB1)

        lC = b.leftCell()
        rC = b.rightCell()

        # pg._y(b.node(0).id(), b.node(1).id(), 'N', nA1.id(),
        #       nB1.id(), ':', lC.id(), rC.id())

        ### only if on outer boundary .. need check!!
        if i == 0:
            ## check the first node
            onOtherBoundary = False
            for _b in nA1.boundSet():
                if _b.marker() > 0 and _b.marker() != marker:
                    onOtherBoundary = True

            if onOtherBoundary is False:
                # there is no other (or outer) boundary on the first
                # node so we skip them
                newNodes.append(nA1)
                b.setRightCell(None)
                rightCells.append(rC)
                continue

        nA2 = mesh.createNode(nA1.pos(), nA1.marker())
        newNodes.append(nA2)

        if rC is not None:
            b.setRightCell(None)
            rightCells.append(rC)
            replaceNode_(mesh, rC, nA1, nA2, marker=b.marker())

    newNodes.append(mesh.node(paths[0][-1]))

    for i in range(len(newNodes) - 1):
        b = mesh.createBoundary(
            [newNodes[i + 1].id(), newNodes[i].id()], marker=boundaryMarker
        )
        b.setLeftCell(rightCells[i])


Mesh.cutBoundary = _Mesh_cutBoundary_


def _Mesh__align_(self, pnts):
    """Align 2D mesh along 3D coordinates.

    Align a xy-mesh along xyz-coordinates.
    x and y coordinates of the 2D mesh will be interpolated to
    x and y of pnts, where depth y from the mesh will become z
    and preserves its values.

    TODO
    ....
        * handle z coordinate if pnts contain z

    Args
    ....
    mesh: :gimliapi:`GIMLI::Mesh`
        2D mesh, assumed to be aligned along x-axis. Depth is y-axis.
    pnts: [[x,y],] | [[dx, x, y],]
        * `shape[1] == 2`: Points that will be interpreted as xyz coordinates.
        * `shape[1] == 3`: interpreted as dx, x, y.
            Dx should start with <=0 max dx should be larger than
            `mesh.xmax() - mesh.xmin()`
    """
    if self.dim() != 2:
        critical("Only 2D meshes can be aligned to 3D coordinates")

    A = None

    pnts = np.asarray(pnts)
    if pnts.ndim == 2:
        if pnts.shape[1] == 2:
            A = np.zeros((pnts.shape[0], 3))

            from ..utils import cumDist

            A[:, 0] = cumDist(pnts[:, 0:2])
            A[:, 1] = pnts[:, 0]
            A[:, 2] = pnts[:, 1]

        elif pnts.shape[1] == 3:
            A = pnts

    if A is None:
        print(pnts)
        critical("Can't, interpret ptns.")

    tn = [n.pos()[0] for n in self.nodes()]
    zn = [n.pos()[1] for n in self.nodes()]

    p = interpolateAlongCurve(A[:, 1:3], tn, tCurve=A[:, 0])

    for i, n in enumerate(self.nodes()):
        n.setPos((p[i][0], p[i][1], zn[i]))

    self.geometryChanged()


Mesh.align = _Mesh__align_


def _Mesh__swapOrientation_(self):
    """Swap orientation from one right-hand-side type into another.

    - xyz (right, up, up) with z pointing upwards
    - NED (North, East, Down) with z pointing downwards
    """
    self.swapCoordinates(0, 1)  # exchange x and y
    self.scale([1, 1, -1])  # revert z


Mesh.swapOrientation = _Mesh__swapOrientation_


def __Mesh__copy(self):
    """Return copy of a mesh."""
    return Mesh(self)


Mesh.copy = __Mesh__copy


def _Mesh__NED_(self):
    """Return NED copy of mesh."""
    m = self.copy()
    m.swapOrientation()
    return m


Mesh.NED = _Mesh__NED_


def _Mesh__midpoint_(self):
    """Return midpoint."""
    return sum(self.bb()) / 2


Mesh.midpoint = _Mesh__midpoint_


def _Mesh__extent_(self, axis=None):
    """Return extent of mesh.

    Parameters
    ----------
    axis : str|int
        axis along to measure the extent
        0|'x' : x direction
        1|'y' : y direction
        2|'z' : z direction
        None|'max' : maximum of x, y, z
        -1|'d' : diagonal

    Example
    -------
    >>> import numpy as np
    >>> import pygimli.meshtools as mt
    >>> m = mt.createGrid(3, 4, 2)
    >>> print(m.extent())
    3.0
    >>> print(m.extent("x"))
    2.0
    >>> print(m.extent(2))
    1.0
    >>> print(np.round(m.extent("d"), 2))
    3.74
    """
    bb = self.bb()
    dist = bb[1] - bb[0]
    if isinstance(axis, str):
        sa0 = axis.lower()[0]
        axis = None if sa0 == "m" else "dxyz".find(sa0) - 1

    if axis is None:
        return max(np.abs(dist))
    elif axis < 0:
        return dist.abs()
    else:
        return abs(dist[axis])


Mesh.extent = _Mesh__extent_


def _Mesh__populate_(self, prop: str, value):
    """Fill property of mesh with values from map or vector.

    Arguments
    ---------
    prop: str
        property to be filled, i.e. mesh[prop]
    value: array|dict|map|float
        values to be sorted into field
        * dict like {1: 100, 2: 1000}
        * map like [[1, 100], [2, 1000]]
        * full length (cellCount) array
        * array indexing into cell markers
        * float
    Return
    ------
    field: array (length cellCount)
    """
    from pygimli.solver import parseMapToCellArray

    if isinstance(value, (float, int)):
        self[prop] = value
    elif isinstance(value, dict):
        self[prop] = parseMapToCellArray(value, self)
    elif hasattr(value, "__iter__"):
        if hasattr(value[0], "__iter__"):
            self[prop] = parseMapToCellArray(value, self)
        elif len(value) == self.cellCount():
            self[prop] = value
        elif len(value) > max(self.cellMarkers()):  # cell marker indexing
            self[prop] = np.array(value)[self.cellMarkers()]
        else:
            raise ValueError("Length mismatch!")

    return self[prop]


Mesh.populate = _Mesh__populate_


def _Mesh__submesh_(self, relation="=", **kwargs):
    """Select sub mesh according to keywords.

    Arguments
    ---------
    relation: str
        logical operation ["=", ">", "<"]

    Keyword Args
    ------------
    **kwargs: dict()
        key:val pairs satisfying self[key] OP val
    """
    isTrue = np.ones(self.cellCount(), dtype=bool)
    for key, val in kwargs.items():
        if key in ["marker", "cellMarker"]:
            prop = self.cellMarkers()
        elif key in self.dataKeys():
            prop = self[key]
        else:
            raise IndexError("Property not in mesh: ", key)

        if relation == ">":
            isk = prop > val
        elif relation == "<":
            isk = prop < val
        elif relation == "!=":
            isk = prop != val
        else:
            isk = prop == val

        isTrue = np.bitwise_and(isTrue, isk)

    return self.createSubMesh(self.cells(np.nonzero(isTrue)[0]))


Mesh.submesh = _Mesh__submesh_


def _Mesh__innerBoundaryCenters_(self):
    """Center of all inner boundaries (C1-constraints)."""
    return [b.center() for b in self.boundaries() if not b.outside()]


Mesh.innerBoundaryCenters = _Mesh__innerBoundaryCenters_


__Mesh__createH2__Orig = Mesh.createH2


def _Mesh__createH2_(self):
    """Create a new refined mesh according to H2 criteria."""
    if self.dim() == 3 and self.isGeometry():
        poly = Mesh(3, isGeometry=True)
        ## non-optimized version, if runtime is an issue, implement
        ## a better core version
        for b in self.boundaries():
            if b.nodeCount() == 4:
                n0 = poly.createNode(b.node(0).pos(), b.node(0).marker())
                n1 = poly.createNode(b.node(1).pos(), b.node(1).marker())
                n2 = poly.createNode(b.node(2).pos(), b.node(2).marker())
                n3 = poly.createNode(b.node(3).pos(), b.node(3).marker())
                n4 = poly.createNode((b.node(0).pos() + b.node(1).pos()) / 2)
                n5 = poly.createNode((b.node(1).pos() + b.node(2).pos()) / 2)
                n6 = poly.createNode((b.node(2).pos() + b.node(3).pos()) / 2)
                n7 = poly.createNode((b.node(3).pos() + b.node(0).pos()) / 2)
                n8 = poly.createNode(
                    (
                        b.node(0).pos()
                        + b.node(1).pos()
                        + b.node(2).pos()
                        + b.node(3).pos()
                    )
                    / 4
                )

                poly.createBoundary(
                    [n0.id(), n4.id(), n8.id(), n7.id()], marker=b.marker()
                )
                poly.createBoundary(
                    [n4.id(), n1.id(), n5.id(), n8.id()], marker=b.marker()
                )
                poly.createBoundary(
                    [n5.id(), n2.id(), n6.id(), n8.id()], marker=b.marker()
                )
                poly.createBoundary(
                    [n6.id(), n3.id(), n7.id(), n8.id()], marker=b.marker()
                )

            elif b.nodeCount() == 3:
                n0 = poly.createNode(b.node(0).pos(), b.node(0).marker())
                n1 = poly.createNode(b.node(1).pos(), b.node(1).marker())
                n2 = poly.createNode(b.node(2).pos(), b.node(2).marker())
                n3 = poly.createNode((b.node(0).pos() + b.node(1).pos()) / 2)
                n4 = poly.createNode((b.node(1).pos() + b.node(2).pos()) / 2)
                n5 = poly.createNode((b.node(2).pos() + b.node(0).pos()) / 2)

                poly.createBoundary(
                    [n0.id(), n3.id(), n5.id()], marker=b.marker()
                )
                poly.createBoundary(
                    [n3.id(), n1.id(), n4.id()], marker=b.marker()
                )
                poly.createBoundary(
                    [n4.id(), n2.id(), n5.id()], marker=b.marker()
                )
                poly.createBoundary(
                    [n3.id(), n4.id(), n5.id()], marker=b.marker()
                )

        return poly

    else:
        return __Mesh__createH2__Orig(self)


Mesh.createH2 = _Mesh__createH2_


def _Mesh__bboxString_(self):
    """Bounding box (x0,y0,x1,y1) integer string."""
    bb = self.boundingBox()
    return f"{bb.xMin():.0f},{bb.yMin():.0f},{bb.xMax():.0f},{bb.yMax():.0f}"


Mesh.bboxString = _Mesh__bboxString_


def _Mesh__upperSurfaceMesh_(self):
    """Return mesh of the upper surface."""
    return extractUpperSurface2dMesh(self)


Mesh.upperSurfaceMesh = _Mesh__upperSurfaceMesh_
