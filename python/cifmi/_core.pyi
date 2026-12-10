"""Structures as read-only objects, read from CIF or built from their parts,
and written as CIF.

The objects are values, as frozen dataclasses are: they compare and hash by
their fields and show them in their repr. Their sequences are tuples; those
of objects are built on first access, the same tuple after.
"""

import os
from collections.abc import Sequence
from typing import Never, final

__all__ = [
    "__version__",
    "Structure",
    "Cell",
    "SpaceGroup",
    "SymmetrySource",
    "Site",
    "Species",
    "Operation",
    "Atom",
    "Diagnostic",
    "read_cif",
    "read_cif_str",
    "write_cif",
    "write_cif_str",
]

__version__: str

@final
class Cell:
    """Cell edge lengths in Å and angles in degrees, as the file gives them."""

    def __new__(
        cls, a: float, b: float, c: float, alpha: float, beta: float, gamma: float
    ) -> Cell: ...
    @property
    def a(self) -> float:
        """Length of the edge a, in Å."""

    @property
    def b(self) -> float:
        """Length of the edge b, in Å."""

    @property
    def c(self) -> float:
        """Length of the edge c, in Å."""

    @property
    def alpha(self) -> float:
        """Angle between b and c, in degrees."""

    @property
    def beta(self) -> float:
        """Angle between a and c, in degrees."""

    @property
    def gamma(self) -> float:
        """Angle between a and b, in degrees."""

@final
class SpaceGroup:
    """The space group as the file names it; what it leaves out is None."""

    def __new__(cls) -> Never: ...
    @property
    def number(self) -> int | None:
        """Number in the International Tables, 1 to 230."""

    @property
    def symbol(self) -> str | None:
        """Hermann-Mauguin symbol, as written."""

    @property
    def hall_symbol(self) -> str | None:
        """Hall symbol, as written."""

@final
class SymmetrySource:
    """Where the operations came from: "listed" in the file under ``tag``,
    looked up in a "table" from the name or number ``value`` given under
    ``tag``, "p1" when nothing usable was given, or "given" with a structure
    built from its parts.
    """

    def __new__(cls) -> Never: ...
    @property
    def kind(self) -> str:
        """ "listed", "table", "p1" or "given"."""

    @property
    def tag(self) -> str | None:
        """The data name the operations are listed under, or the space-group
        name or number is given under; None for "p1" and "given".
        """

    @property
    def value(self) -> str | None:
        """The space-group name or number as the file gives it, for "table";
        None otherwise.
        """

@final
class Species:
    """A species on a site."""

    def __new__(
        cls,
        label: str,
        element: str,
        occupancy: float,
        oxidation: float = 0.0,
        u_iso: float = 0.0,
    ) -> Species:
        """``element`` is a symbol such as "Fe", or "D" for deuterium.

        Raises
        ------
        ValueError
            If ``element`` is not an element's symbol.
        """

    @property
    def label(self) -> str:
        """Label of the file's row this species comes from; of the first, when
        rows of one species merge.
        """

    @property
    def element(self) -> str:
        """Element symbol, such as "Fe"; "D" for deuterium."""

    @property
    def occupancy(self) -> float:
        """Share of the site, 0 to 1."""

    @property
    def oxidation(self) -> float:
        """Oxidation state from the file; 0 when absent."""

    @property
    def u_iso(self) -> float:
        """Isotropic displacement U in Å²; 0 when absent."""

@final
class Site:
    """A site of the asymmetric unit."""

    def __new__(
        cls, label: str, fractional: Sequence[float], species: Sequence[Species]
    ) -> Site: ...
    @property
    def label(self) -> str:
        """Label of the first row on the site, its first species' label."""

    @property
    def fractional(self) -> tuple[float, float, float]:
        """Fractional coordinates the site's atoms are generated from."""

    @property
    def species(self) -> tuple[Species, ...]:
        """Species on the site, in the order the rows list them."""

@final
class Operation:
    """x' = R x + t on fractional coordinates."""

    def __new__(
        cls, rotation: Sequence[Sequence[int]], translation: Sequence[float]
    ) -> Operation: ...
    @property
    def rotation(
        self,
    ) -> tuple[tuple[int, int, int], tuple[int, int, int], tuple[int, int, int]]:
        """The rotation R, by rows."""

    @property
    def translation(self) -> tuple[float, float, float]:
        """The translation t, in fractional coordinates."""

@final
class Atom:
    """An atom of the unit cell: an image of a site."""

    def __new__(cls) -> Never: ...
    @property
    def site(self) -> int:
        """Index of its site in ``sites``."""

    @property
    def fractional(self) -> tuple[float, float, float]:
        """Fractional coordinates, wrapped into the cell."""

@final
class Diagnostic:
    """Something the file left open or got wrong, reported rather than fixed."""

    def __new__(cls) -> Never: ...
    @property
    def kind(self) -> str:
        """A stable name, such as "setting-chosen"."""

    @property
    def message(self) -> str:
        """What was found, naming the data, rows or values involved."""

@final
class Structure:
    """A crystal structure read from one CIF data block, or built from its parts
    as they are by ``Structure(name, cell, operations, sites)``: the vectors set
    from the cell and the atoms as the sites' orbits, with no space-group
    names, the symmetry source "given" and no diagnostics. Parts that cannot
    be written as a CIF that cifmi reads raise ValueError with the reason.
    """

    def __new__(
        cls,
        name: str,
        cell: Cell,
        operations: Sequence[Operation],
        sites: Sequence[Site],
    ) -> Structure: ...
    @property
    def name(self) -> str:
        """Name of the data block, without ``data_``."""

    @property
    def cell(self) -> Cell:
        """The cell, with the symmetry of ``operations``: read from CIF, the mean
        of the file's cell's images under them; built from parts, the cell as
        given.
        """

    @property
    def vectors(
        self,
    ) -> tuple[
        tuple[float, float, float],
        tuple[float, float, float],
        tuple[float, float, float],
    ]:
        """Cell vectors a, b, c as rows in Cartesian Å, set from ``cell`` with c
        along z and a in the xz plane.
        """

    @property
    def space_group(self) -> SpaceGroup:
        """The space group as the file names it."""

    @property
    def symmetry_source(self) -> SymmetrySource:
        """Where ``operations`` came from."""

    @property
    def sites(self) -> tuple[Site, ...]:
        """The asymmetric unit: the file's atom rows, those on one position (up
        to symmetry) merged into one site.
        """

    @property
    def operations(self) -> tuple[Operation, ...]:
        """Operations that generate ``atoms`` from ``sites``."""

    @property
    def atoms(self) -> tuple[Atom, ...]:
        """Every atom of the unit cell."""

    @property
    def diagnostics(self) -> tuple[Diagnostic, ...]:
        """What the reader found that the file left open or got wrong, in the
        order found.
        """

def read_cif(path: str | os.PathLike[str], *, block: str | None = None) -> Structure:
    """Read the first structure in a CIF file; ``block`` names the data block to
    read, by default the first that lists atom positions and yields a
    structure.

    Raises
    ------
    OSError
        If the file cannot be read, such as ``FileNotFoundError`` when it does
        not exist.
    ValueError
        If the text is not CIF or no data block yields a structure, with the
        reason.
    """

def read_cif_str(text: str, *, block: str | None = None) -> Structure:
    """Read the first structure in CIF text (see ``read_cif``).

    Raises
    ------
    ValueError
        If the text is not CIF or no data block yields a structure, with the
        reason.
    """

def write_cif(path: str | os.PathLike[str], structure: Structure) -> None:
    """Write a structure to a CIF file, as ``write_cif_str`` writes it.

    Raises
    ------
    OSError
        If the file cannot be written, such as ``FileNotFoundError`` when its
        folder does not exist.
    ValueError
        If the structure cannot be written as a CIF that cifmi reads, with the
        reason.
    """

def write_cif_str(structure: Structure) -> str:
    """A structure, read or built, as CIF 1.1 text: one data block in the core
    dictionary's names, in the structure's own setting, which ``read_cif_str``
    reads back as the same structure for one cifmi read.

    Raises
    ------
    ValueError
        If the structure cannot be written as a CIF that cifmi reads, with the
        reason.
    """
