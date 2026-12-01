# Erzeugt von tools/make_stubs.py (pybind11-stubgen) aus dem gebauten Modul; nicht von Hand aendern.
"""
CliffordBem: koordinatenfreie Randelementmethode der Nano-Optik in Cl3(C) (C++-Kern)
"""
from __future__ import annotations
import collections.abc
import numpy
import numpy.typing
import typing

_Vec3Like: typing.TypeAlias = collections.abc.Sequence[float] | numpy.typing.NDArray[numpy.float64]
_CVec3Like: typing.TypeAlias = collections.abc.Sequence[complex] | numpy.typing.NDArray[numpy.complex128]
__all__: list[str] = ['AcaMode', 'Adjacency', 'BLADE_NAMES', 'BeamField', 'BoundaryOperator', 'CauchyOperator', 'ChiralCauchyOperator', 'Coating', 'ConstantMaterial', 'CurvedCauchyOperator', 'CurvedHMatrix', 'CurvedKernelEntries', 'CurvedLayeredGeometry', 'CurvedLayeredScatteringProblem', 'CurvedLayeredTransmissionOperator', 'CurvedNearCache', 'CurvedNearParams', 'CurvedNearStatic', 'CurvedScatteringProblem', 'CurvedTwoPortBody', 'CurvedTwoPortProblem', 'DipoleField', 'DipolePolarizability', 'DipoleRates', 'EntryParams', 'FeatureSet', 'FieldGradient', 'GmresResult', 'HAS_OPENMP', 'HMatrixParams', 'HStats', 'HodlrParams', 'IncidentField', 'KernelEntries', 'KernelHMatrix', 'LayeredGeometry', 'LayeredResult', 'LayeredScatteringProblem', 'LayeredTransmissionOperator', 'LinearCauchyOperator', 'LinearKernelEntries', 'LinearScatteringProblem', 'Material', 'Medium', 'Multivector', 'NearFieldEvaluator', 'NearFieldOperator', 'NearFieldOptions', 'PlaneWaveField', 'PlaneWaveIncidence', 'PlaneWaveResult', 'QuadraticMesh', 'ScatteringProblem', 'SolveOptions', 'TabulatedMaterial', 'ThinBody', 'ThinLayerModel', 'ThinLayerScatteringProblem', 'TransmissionOperator', 'TriangleMesh', 'TwoPortBody', 'TwoPortLayerProblem', 'TwoPortOptions', 'ZeroField', 'blade_grade', 'blade_sign', 'chiral_dipole_field', 'circular_polarization', 'curved_layered_near_params', 'curved_near_field_options', 'curved_near_static', 'dipole_field', 'dipole_particle_force', 'dipole_rates', 'distance_to_surface', 'emitter_force', 'exterior_near_field', 'exterior_near_field_curved', 'extinction_cross_section', 'extinction_cross_section_curved', 'extinction_cross_section_linear', 'extinction_in_medium', 'far_field', 'far_field_E', 'far_field_curved', 'far_field_linear', 'fields_with_gradients', 'fluorescence_enhancement', 'force_from_far_field', 'force_from_traces', 'force_on_offset', 'force_on_sphere', 'forward_amplitude', 'forward_amplitude_in_medium', 'forward_amplitude_linear', 'free_dipole_im', 'free_dipole_recoil', 'gmres', 'group_by_clusters', 'group_by_features', 'helicity_part', 'helicity_projector', 'helicity_projector_sign', 'layered_entry_params', 'lebedev', 'linear_hmatrix', 'linear_to_constant', 'linear_trace_value', 'make_cube_graded', 'make_cube_uniform', 'make_icosphere', 'make_icosphere_graded', 'make_quadratic', 'make_quadratic_sphere', 'near_field_evaluator', 'near_field_evaluator_curved', 'offset_surface', 'omp_threads', 'pi', 'plane_wave_evaluator', 'plane_wave_incidence', 'plane_wave_trace', 'plane_wave_trace_curved', 'plane_wave_trace_linear', 'polarizability_from_mie', 'project_dipole', 'project_incident_curved', 'project_plane_wave', 'project_plane_wave_linear', 'project_point_source_curved', 'quadratic_icosphere', 'radiated_momentum', 'read_gmsh', 'read_gmsh_quadratic', 'require_separated', 'scattered_field', 'scattered_field_curved', 'scattered_field_curved_hmatrix', 'set_num_threads', 'signed_volume', 'stress_dot_normal', 'translated', 'transmission_map', 'winding_number', 'write_gmsh22', 'write_gmsh22_quadratic']
class Multivector:
    """
    Element der komplexifizierten Clifford-Algebra Cl3(C).
    
    Koeffizienten in der Blade-Basis (Bitmasken) 1, e1, e2, e12, e3, e13, e23, e123. Die imaginaere Einheit i
    (komplexe Koeffizienten) ist vom Pseudoskalar I = e123 verschieden. Multivektoren sind unveraenderlich;
    Operationen liefern neue Objekte. ``*`` ist das geometrische Produkt.
    
    Beispiel::
    
        e1, e2 = Multivector.blade(1), Multivector.blade(2)
        (e1 * e2)["e12"]          # 1
        I = Multivector.blade(7); (I * I)["1"]   # -1
    """
    __hash__: typing.ClassVar[None] = None  # type: ignore[assignment]
    @staticmethod
    def blade(blade: typing.Any, value: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = (1+0j)) -> Multivector:
        """
        Blade als Index (Bitmaske 0..7) oder Name ('e1', 'e12', 'I', ...)
        """
    @staticmethod
    def scalar(value: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    @staticmethod
    def vector(v: _CVec3Like) -> Multivector:
        """
        Vektor v1 e1 + v2 e2 + v3 e3
        """
    @typing.overload
    def __add__(self, arg0: Multivector) -> Multivector:
        ...
    @typing.overload
    def __add__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def __copy__(self) -> Multivector:
        ...
    def __deepcopy__(self, memo: dict) -> Multivector:
        ...
    def __eq__(self, arg0: Multivector) -> bool:  # type: ignore[override]
        ...
    def __getitem__(self, arg0: typing.Any) -> complex:
        ...
    def __getstate__(self) -> tuple[numpy.typing.NDArray[numpy.complex128]]:
        ...
    @typing.overload
    def __init__(self) -> None:
        """
        Null-Multivektor
        """
    @typing.overload
    def __init__(self, coefficients: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> None:
        """
        aus 8 Koeffizienten (Blade-Reihenfolge 1, e1, e2, e12, e3, e13, e23, e123)
        """
    def __len__(self) -> int:
        ...
    @typing.overload
    def __mul__(self, arg0: Multivector) -> Multivector:
        ...
    @typing.overload
    def __mul__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def __neg__(self) -> Multivector:
        ...
    def __radd__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def __repr__(self) -> str:
        ...
    def __rmul__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def __rsub__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __sub__(self, arg0: Multivector) -> Multivector:
        ...
    @typing.overload
    def __sub__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def __truediv__(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> Multivector:
        ...
    def grade(self, k: typing.SupportsInt | typing.SupportsIndex) -> Multivector:
        """
        Anteil vom Grad k
        """
    def inverse(self) -> Multivector:
        ...
    def involute(self) -> Multivector:
        """
        Grad-Involution (ungerade Grade wechseln das Vorzeichen)
        """
    def left_matrix(self) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Linksmultiplikation L(M) als (8, 8)-Matrix: (M X).c = L(M) @ X.c
        """
    def norm2(self) -> float:
        """
        Summe der Betragsquadrate der Koeffizienten
        """
    def pseudoscalar_part(self) -> complex:
        ...
    def reverse(self) -> Multivector:
        """
        Reversion (Grad 2 und 3 wechseln das Vorzeichen)
        """
    def scalar_part(self) -> complex:
        ...
    def vector_part(self) -> _CVec3Like:
        """
        Vektoranteil (x, y, z)
        """
    @property
    def c(self) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Koeffizienten (Kopie)
        """
class Medium:
    """
    Pasteur-Medium: D = eps E + i chi H, B = mu H - i chi E (chi = 0: achiral). Einheiten mit eps0 = mu0 = 1,
    Zeitkonvention exp(-i omega t), Absorption Im eps > 0.
    """
    def __copy__(self) -> Medium:
        ...
    def __deepcopy__(self, memo: dict) -> Medium:
        ...
    def __getstate__(self) -> tuple[complex, complex, complex]:
        ...
    def __init__(self, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = (1+0j), mu: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = (1+0j), chi: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = 0j) -> None:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def k(self, omega: typing.SupportsFloat | typing.SupportsIndex, helicity: typing.SupportsInt | typing.SupportsIndex = 0) -> complex:
        """
        Wellenzahl; helicity = +-1: k_pm = omega (sqrt(eps mu) -+ chi), 0: achiral
        """
    @property
    def chi(self) -> complex:
        ...
    @chi.setter
    def chi(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def chiral(self) -> bool:
        ...
    @property
    def eps(self) -> complex:
        ...
    @eps.setter
    def eps(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def mu(self) -> complex:
        ...
    @mu.setter
    def mu(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class Material:
    """
    Materialmodell eps(lambda_nm)
    """
    def __repr__(self) -> str:
        ...
    @typing.overload
    def eps(self, lambda_nm: typing.SupportsFloat | typing.SupportsIndex) -> complex:
        """
        Permittivitaet bei der Vakuumwellenlaenge lambda (nm)
        """
    @typing.overload
    def eps(self, lambda_nm: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        vektorisiert
        """
    def medium(self, lambda_nm: typing.SupportsFloat | typing.SupportsIndex, chi: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = 0j) -> Medium:
        """
        Medium bei der Wellenlaenge lambda (nicht magnetisch)
        """
    @property
    def name(self) -> str:
        ...
class ConstantMaterial(Material):
    def __init__(self, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class TabulatedMaterial(Material):
    """
    tabellierte (n, k) ueber lambda in nm, lineare Interpolation
    """
    @staticmethod
    def from_yaml(path: str) -> TabulatedMaterial:
        """
        refractiveindex.info-YAML ('tabulated nk', lambda in um)
        """
    def __init__(self, name: str, lambda_nm: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], n: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], k: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> None:
        ...
    @property
    def lambda_max(self) -> float:
        ...
    @property
    def lambda_min(self) -> float:
        ...
class AcaMode:
    """
    Members:
    
      Joint
    
      Componentwise
    
      Multivector
    """
    Componentwise: typing.ClassVar[AcaMode]
    Joint: typing.ClassVar[AcaMode]
    Multivector: typing.ClassVar[AcaMode]
    __members__: typing.ClassVar[dict[str, AcaMode]]
    @typing.overload
    def __eq__(self, other: AcaMode) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: AcaMode) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ThinLayerModel:
    """
    Members:
    
      Jump1
    
      Dirac1
    
      Dirac2
    
      Dirac2Fit
    """
    Dirac1: typing.ClassVar[ThinLayerModel]
    Dirac2: typing.ClassVar[ThinLayerModel]
    Dirac2Fit: typing.ClassVar[ThinLayerModel]
    Jump1: typing.ClassVar[ThinLayerModel]
    __members__: typing.ClassVar[dict[str, ThinLayerModel]]
    @typing.overload
    def __eq__(self, other: ThinLayerModel) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: ThinLayerModel) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class Adjacency:
    """
    Members:
    
      None_
    
      Vertex
    
      Edge
    
      Coincident
    """
    Coincident: typing.ClassVar[Adjacency]
    Edge: typing.ClassVar[Adjacency]
    None_: typing.ClassVar[Adjacency]
    Vertex: typing.ClassVar[Adjacency]
    __members__: typing.ClassVar[dict[str, Adjacency]]
    @typing.overload
    def __eq__(self, other: Adjacency) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: Adjacency) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class HMatrixParams:
    """
    Parameter der H-Matrix-Kompression
    """
    def __copy__(self) -> HMatrixParams:
        ...
    def __deepcopy__(self, memo: dict) -> HMatrixParams:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> HMatrixParams:
        """
        Kopie
        """
    @property
    def aca_plus(self) -> bool:
        """
        ACA+ statt teilpivotisierter ACA
        """
    @aca_plus.setter
    def aca_plus(self, arg0: bool) -> None:
        ...
    @property
    def eps(self) -> float:
        """
        relative ACA-Toleranz je Block
        """
    @eps.setter
    def eps(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def eta(self) -> float:
        """
        Zulaessigkeit min(diam) <= eta dist
        """
    @eta.setter
    def eta(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def exact_in_lowrank(self) -> bool:
        """
        ACA mit exakten Eintraegen
        """
    @exact_in_lowrank.setter
    def exact_in_lowrank(self, arg0: bool) -> None:
        ...
    @property
    def leaf(self) -> int:
        """
        maximale Blattgroesse
        """
    @leaf.setter
    def leaf(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def max_kdiam(self) -> float:
        """
        |k| diam <= max_kdiam
        """
    @max_kdiam.setter
    def max_kdiam(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def mode(self) -> AcaMode:
        """
        AcaMode
        """
    @mode.setter
    def mode(self, arg0: AcaMode) -> None:
        ...
    @property
    def point_aca(self) -> bool:
        """
        gekruemmte Elemente: ACA auf Quadraturpunkten statt auf Elementpaaren
        """
    @point_aca.setter
    def point_aca(self, arg0: bool) -> None:
        ...
    @property
    def sep_factor(self) -> float:
        """
        zusaetzlich dist > sep_factor * h_max; 0 = aus
        """
    @sep_factor.setter
    def sep_factor(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def single_precision(self) -> bool:
        """
        Eintraege als complex<float> speichern (halber Speicher)
        """
    @single_precision.setter
    def single_precision(self, arg0: bool) -> None:
        ...
class EntryParams:
    """
    Parameter der Eintragsauswertung (Nahfeldquadratur)
    """
    def __copy__(self) -> EntryParams:
        ...
    def __deepcopy__(self, memo: dict) -> EntryParams:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> EntryParams:
        """
        Kopie
        """
    @property
    def adapt_depth(self) -> int:
        """
        maximale Halbierungstiefe
        """
    @adapt_depth.setter
    def adapt_depth(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def adapt_ratio(self) -> float:
        """
        Umkreisradius < adapt_ratio * Abstand
        """
    @adapt_ratio.setter
    def adapt_ratio(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def adapt_to_boundary(self) -> bool:
        """
        Randabstand fuer parallele Flaechen
        """
    @adapt_to_boundary.setter
    def adapt_to_boundary(self, arg0: bool) -> None:
        ...
    @property
    def adaptive_outer(self) -> bool:
        """
        adaptive aeussere Regel
        """
    @adaptive_outer.setter
    def adaptive_outer(self, arg0: bool) -> None:
        ...
    @property
    def cache_near(self) -> bool:
        """
        Nahpaare vorab berechnen
        """
    @cache_near.setter
    def cache_near(self, arg0: bool) -> None:
        ...
    @property
    def near_factor(self) -> float:
        """
        Nahpaar, wenn Schwerpunktabstand < near_factor * max(h_i, h_j)
        """
    @near_factor.setter
    def near_factor(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def near_subdivision(self) -> int:
        """
        feste aeussere Regel: sub^2 * 7 Punkte
        """
    @near_subdivision.setter
    def near_subdivision(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def sa_order(self) -> int:
        """
        halbanalytische Regel: Gauss-Punkte je Richtung
        """
    @sa_order.setter
    def sa_order(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def sauter_schwab(self) -> bool:
        """
        benachbarte Paare mit Sauter-Schwab
        """
    @sauter_schwab.setter
    def sauter_schwab(self, arg0: bool) -> None:
        ...
    @property
    def ss_max_aspect(self) -> float:
        """
        Sauter-Schwab nur bis zu diesem Seitenverhaeltnis
        """
    @ss_max_aspect.setter
    def ss_max_aspect(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def ss_order(self) -> int:
        """
        Gauss-Punkte je Richtung (Sauter-Schwab)
        """
    @ss_order.setter
    def ss_order(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
class SolveOptions:
    """
    GMRES-Optionen
    """
    def __copy__(self) -> SolveOptions:
        ...
    def __deepcopy__(self, memo: dict) -> SolveOptions:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> SolveOptions:
        """
        Kopie
        """
    @property
    def max_iter(self) -> int:
        """
        hoechstens so viele Iterationen
        """
    @max_iter.setter
    def max_iter(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def restart(self) -> int:
        """
        Neustartlaenge
        """
    @restart.setter
    def restart(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def tol(self) -> float:
        """
        relative Residuumstoleranz
        """
    @tol.setter
    def tol(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class HodlrParams:
    """
    Parameter der HODLR-Faktorisierung
    """
    def __copy__(self) -> HodlrParams:
        ...
    def __deepcopy__(self, memo: dict) -> HodlrParams:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> HodlrParams:
        """
        Kopie
        """
    @property
    def eps(self) -> float:
        """
        Toleranz der Nebendiagonalbloecke
        """
    @eps.setter
    def eps(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def leaf(self) -> int:
        """
        Blattgroesse (Dreiecke)
        """
    @leaf.setter
    def leaf(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
class NearFieldOptions:
    """
    Optionen der Nahfeldauswertung
    """
    def __copy__(self) -> NearFieldOptions:
        ...
    def __deepcopy__(self, memo: dict) -> NearFieldOptions:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> NearFieldOptions:
        """
        Kopie
        """
    @property
    def eps(self) -> float:
        """
        ACA-Toleranz
        """
    @eps.setter
    def eps(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def hmatrix_min_points(self) -> int:
        """
        H-Matrix ab so vielen Punkten (0: immer)
        """
    @hmatrix_min_points.setter
    def hmatrix_min_points(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
class TwoPortOptions:
    """
    Optionen der Zweitor-Formulierung
    """
    def __copy__(self) -> TwoPortOptions:
        ...
    def __deepcopy__(self, memo: dict) -> TwoPortOptions:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> TwoPortOptions:
        """
        Kopie
        """
    @property
    def curvature(self) -> bool:
        """
        B in der Schichtmitte (Kruemmung)
        """
    @curvature.setter
    def curvature(self, arg0: bool) -> None:
        ...
    @property
    def inner_tol(self) -> float:
        """
        GMRES-Toleranz der Resolventen
        """
    @inner_tol.setter
    def inner_tol(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def poles(self) -> int:
        """
        Pole je Schicht; -1: automatisch
        """
    @poles.setter
    def poles(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def precond_steps(self) -> int:
        """
        nur gekruemmtes Zweitor: innere Schritte des Vorkonditionierers (-1 automatisch)
        """
    @precond_steps.setter
    def precond_steps(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def split(self) -> float:
        """
        Unterteilung dicker Schichten (0: aus)
        """
    @split.setter
    def split(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class HStats:
    """
    Statistik einer H-Matrix
    """
    def __repr__(self) -> str:
        ...
    @property
    def bytes(self) -> float:
        ...
    @property
    def entries_dense(self) -> int:
        ...
    @property
    def entries_lowrank(self) -> int:
        ...
    @property
    def entry_bytes(self) -> float:
        ...
    @property
    def max_rank(self) -> int:
        ...
    @property
    def mean_rank(self) -> float:
        ...
    @property
    def n_dense(self) -> int:
        ...
    @property
    def n_lowrank(self) -> int:
        ...
    @property
    def seconds(self) -> float:
        ...
class TriangleMesh:
    """
    Dreiecksnetz aus ebenen Dreiecken (gegen den Uhrzeigersinn um die Aussennormale).
    
    Die Arrays (points, triangles, normals, centroids, areas, hmax) sind Kopien; ein Netz wird nicht an Ort und
    Stelle veraendert, sondern neu erzeugt (z. B. ``TriangleMesh(2 * m.points, m.triangles)`` oder ``translated``).
    """
    def __copy__(self) -> TriangleMesh:
        ...
    def __deepcopy__(self, memo: dict) -> TriangleMesh:
        ...
    def __getstate__(self) -> tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.int32]]:
        ...
    def __init__(self, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], triangles: typing.Annotated[numpy.typing.ArrayLike, numpy.int64], orient_outward: bool = False, center: _Vec3Like = ...) -> None:
        """
        Netz aus Knoten (n, 3) und Dreiecken (N, 3); orient_outward: fuer sternfoermige Gebiete um center nach aussen drehen
        """
    def __len__(self) -> int:
        """
        Zahl der Dreiecke
        """
    def __repr__(self) -> str:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def copy(self) -> TriangleMesh:
        ...
    def vertices(self, t: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.float64]:
        """
        Ecken des Dreiecks t als (3, 3)
        """
    @property
    def areas(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        Flaecheninhalte (N,)
        """
    @property
    def centroids(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        Schwerpunkte (N, 3)
        """
    @property
    def hmax(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        laengste Kante je Dreieck (N,)
        """
    @property
    def n_points(self) -> int:
        ...
    @property
    def normals(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        Aussennormalen (N, 3)
        """
    @property
    def points(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        Knoten (n, 3)
        """
    @property
    def triangles(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        Dreiecke (N, 3), Knotenindizes
        """
    @property
    def unknowns(self) -> int:
        """
        8 N (Laenge einer Spur)
        """
class FeatureSet:
    """
    Ecken und Kanten eines Koerpers (Kanten-/Eckbloecke)
    """
    @staticmethod
    def cube(a: typing.SupportsFloat | typing.SupportsIndex = 1.0, center: _Vec3Like = ...) -> FeatureSet:
        """
        Wuerfel center + [-a, a]^3
        """
    def __init__(self) -> None:
        ...
    def append(self, other: FeatureSet) -> None:
        ...
    @property
    def edges(self) -> list[tuple[_Vec3Like, _Vec3Like]]:
        ...
    @edges.setter
    def edges(self, arg0: collections.abc.Sequence[tuple[_Vec3Like, _Vec3Like]]) -> None:
        ...
    @property
    def vertices(self) -> list[_Vec3Like]:
        ...
    @vertices.setter
    def vertices(self, arg0: collections.abc.Sequence[_Vec3Like]) -> None:
        ...
class KernelEntries:
    """
    Eintragsauswertung des Cauchy-Operators E_k: Kernkomponenten K(i, j) = int_tau_i int_tau_j Phi_k(x - y) dS_y dS_x
    (Skalar + Vektor, 4 komplexe Werte). Haelt das Netz am Leben.
    """
    def __init__(self, mesh: TriangleMesh, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, params: EntryParams = ...) -> None:
        ...
    def adjacency(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> Adjacency:
        ...
    def aspect(self, t: typing.SupportsInt | typing.SupportsIndex) -> float:
        """
        Seitenverhaeltnis h^2 / (2 A)
        """
    def exact(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        """
        genaue Eintraege (Nahfeld, Sauter-Schwab oder Gauss je nach Paar)
        """
    def far(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Gauss-Fernfeldregel (nur fuer getrennte Paare genau)
        """
    def is_near(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    def near(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    @property
    def near_pairs(self) -> int:
        ...
    @property
    def near_seconds(self) -> float:
        ...
    @property
    def wavenumber(self) -> complex:
        ...
class KernelHMatrix:
    """
    H-Matrix der vier Kernkomponenten (ACA)
    """
    def __init__(self, entries: KernelEntries, params: HMatrixParams = ...) -> None:
        ...
    def __len__(self) -> int:
        ...
    def apply(self, Z: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Y_i = sum_c sum_j K_c(i, j) Z_(j, c), Z: N x 4 x 8, Y: N x 8
        """
    @property
    def stats(self) -> HStats:
        ...
class BoundaryOperator:
    """
    Randoperator auf der stueckweise konstanten Basis (8 Komponenten je Dreieck)
    """
    def __len__(self) -> int:
        ...
    def __matmul__(self, arg0: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    @property
    def shape(self) -> tuple[int, int]:
        ...
class CauchyOperator(BoundaryOperator):
    """
    Cauchy-Randoperator E_k (Involution: E E = 1)
    """
    def __init__(self, mesh: TriangleMesh, H: KernelHMatrix) -> None:
        ...
class ChiralCauchyOperator(BoundaryOperator):
    """
    chiraler Innenoperator P+ E_(k+) + P- E_(k-)
    """
    def __init__(self, E_plus: BoundaryOperator, E_minus: BoundaryOperator) -> None:
        ...
class TransmissionOperator:
    """
    T_1 = 1/2 (1 + E_2) + 1/2 (1 - E_1) J
    """
    @typing.overload
    def __init__(self, mesh: TriangleMesh, E_inner: BoundaryOperator, E_outer: BoundaryOperator, inner: Medium, outer: Medium) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: TriangleMesh, E_inner: BoundaryOperator, E_outer: BoundaryOperator, inner_per_triangle: collections.abc.Sequence[Medium], outer: Medium) -> None:
        ...
    def __len__(self) -> int:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def precondition(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        punktweise Vorkonditionierung 2 (1 + J)^-1
        """
    @property
    def J(self) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Transmissionsabbildungen je Dreieck (N, 8, 8)
        """
class GmresResult:
    def __repr__(self) -> str:
        ...
    @property
    def converged(self) -> bool:
        ...
    @property
    def iterations(self) -> int:
        ...
    @property
    def rel_residual(self) -> float:
        ...
class PlaneWaveResult:
    """
    Loesung von ScatteringProblem
    """
    def __repr__(self) -> str:
        ...
    @property
    def forward(self) -> complex:
        """
        Vorwaertsamplitude S(0) (Bohren-Huffman)
        """
    @property
    def h(self) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Gesamtspur aussen (8 N), Kopie
        """
    @property
    def iterations(self) -> int:
        ...
    @property
    def residual(self) -> float:
        ...
    @property
    def sigma_ext(self) -> float:
        """
        Extinktionsquerschnitt (optisches Theorem), in Einheiten^2
        """
class LayeredResult:
    """
    Loesung der geschichteten Probleme
    """
    def __repr__(self) -> str:
        ...
    @property
    def forward(self) -> complex:
        ...
    @property
    def h(self) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Spuren (Layered: alle Flaechen; Zweitor: Gesamtvektor, Aussenspur = erste 8 N), Kopie
        """
    @property
    def iterations(self) -> int:
        ...
    @property
    def residual(self) -> float:
        ...
    @property
    def sigma_ext(self) -> float:
        ...
class Coating:
    """
    Schicht mit Dicke und Medium
    """
    medium: Medium
    def __init__(self, thickness: typing.SupportsFloat | typing.SupportsIndex, medium: Medium) -> None:
        ...
    def __repr__(self) -> str:
        ...
    @property
    def thickness(self) -> float:
        ...
    @thickness.setter
    def thickness(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class ScatteringProblem:
    """
    Streuproblem fuer einen oder mehrere homogene Koerper (auch chiral) in einem Aussenmedium (auch chiral).
    Baut die Randoperatoren als H-Matrizen und T_1; loest fuer ebene Wellen oder beliebige rechte Seiten.
    
    Laengen in einer frei gewaehlten Einheit L, omega = k0 = 2 pi L / lambda (eps0 = mu0 = 1); sigma_ext in L^2.
    
    Beispiel::
    
        P = ScatteringProblem(make_icosphere(8), Medium(eps=-11 + 1.2j), omega=0.5)
        r = P.solve_plane_wave(d=(0, 0, 1), p=(1, 0, 0))
        Q = r.sigma_ext / pi
    """
    @typing.overload
    def __init__(self, bodies: collections.abc.Sequence[TriangleMesh], media: collections.abc.Sequence[Medium], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., union_interior: bool = False) -> None:
        """
        mehrere Koerper (getrennte, nach aussen orientierte geschlossene Flaechen), Medium je Koerper
        """
    @typing.overload
    def __init__(self, body: TriangleMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ...) -> None:
        """
        ein Koerper
        """
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        T_1 x
        """
    def inner_block(self, triangles: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Innenoperator E_1 auf B x B, dicht (8|B| x 8|B|)
        """
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> PlaneWaveResult:
        """
        ebene Welle mit Richtung d und (komplexer) Polarisation p; im chiralen Aussenmedium nur zirkular
        """
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> PlaneWaveResult:
        """
        beliebige einfallende Spur b (z. B. project_dipole); r.h = Gesamtspur
        """
    def system_entry(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        """
        8x8-Block T_ij des Systems (exakte Eintraege)
        """
    def use_block_preconditioner(self, groups: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]]) -> None:
        """
        Blockvorkonditionierung (Gruppen aus group_by_clusters / group_by_features)
        """
    def use_gcrodr(self, k: typing.SupportsInt | typing.SupportsIndex = 20, m: typing.SupportsInt | typing.SupportsIndex = 80) -> None:
        """
        GCRO-DR mit k harmonischen Ritz-Vektoren
        """
    def use_hodlr_preconditioner(self, params: HodlrParams = ...) -> None:
        """
        HODLR-Faktorisierung als Vorkonditionierer
        """
    def use_recycling(self, max_recycle: typing.SupportsInt | typing.SupportsIndex = 120) -> None:
        """
        Krylov-Recycling fuer folgende Loesungen
        """
    @property
    def T(self) -> TransmissionOperator:
        """
        Transmissionsoperator
        """
    @property
    def block_info(self) -> typing.Any:
        ...
    @property
    def bodies(self) -> list[TriangleMesh]:
        """
        Teilnetze (Kopien)
        """
    @property
    def body_begin(self) -> list[int]:
        """
        erster Dreiecksindex je Koerper, zuletzt die Gesamtzahl
        """
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def hodlr_info(self) -> typing.Any:
        ...
    @property
    def mesh(self) -> TriangleMesh:
        """
        Vereinigung aller Koerper
        """
    @property
    def recycled(self) -> int:
        ...
    @property
    def unknowns(self) -> int:
        ...
class LayeredGeometry:
    """
    Grenzflaechengraph: geschlossene Flaechen, je mit Innen- und Aussengebiet; Gebiet 0 ist der Aussenraum.
    """
    def __init__(self, exterior: Medium = ...) -> None:
        ...
    def add_body(self, surface: TriangleMesh, inner: Medium, parent: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        """
        homogener Koerper; gibt sein Gebiet zurueck
        """
    def add_coated_body(self, surface: TriangleMesh, core: Medium, coatings: collections.abc.Sequence[Coating], outward: bool = True, parent: typing.SupportsInt | typing.SupportsIndex = 0) -> list[int]:
        """
        beschichteter Koerper, Schichten von innen nach aussen (Parallelflaechen)
        """
    def add_layered_body(self, surfaces_outer_first: collections.abc.Sequence[TriangleMesh], media: collections.abc.Sequence[Medium], parent: typing.SupportsInt | typing.SupportsIndex = 0) -> list[int]:
        """
        verschachtelte Flaechen von aussen nach innen
        """
    def add_region(self, medium: Medium) -> int:
        """
        neues Gebiet; gibt seinen Index zurueck
        """
    def add_surface(self, mesh: TriangleMesh, inside: typing.SupportsInt | typing.SupportsIndex, outside: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Flaeche zwischen zwei Gebieten
        """
    @property
    def inside(self) -> list[int]:
        ...
    @property
    def outside(self) -> list[int]:
        ...
    @property
    def region_medium(self) -> list[Medium]:
        ...
    @property
    def surfaces(self) -> list[TriangleMesh]:
        ...
    @property
    def triangles(self) -> int:
        ...
class LayeredTransmissionOperator:
    def __len__(self) -> int:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def precondition(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
class LayeredScatteringProblem:
    """
    exakte Rechnung fuer geschichtete/beschichtete Koerper
    """
    def __init__(self, geometry: LayeredGeometry, omega: typing.SupportsFloat | typing.SupportsIndex, hmatrix: HMatrixParams = ..., entries: EntryParams = ...) -> None:
        ...
    def exterior_trace(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Gesamtspur auf exterior_mesh aus den Spuren aller Flaechen
        """
    def locate(self, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.int32]:
        """
        Gebiet je Punkt (0 = Aussenraum)
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], d: _Vec3Like, p: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        Gesamtfeld an beliebigen Punkten, auch in Kernen und Schichten (ebene Welle); dict mit region
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], incident: IncidentField, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        dasselbe fuer ein einfallendes Feld des Kerns
        """
    def region_representation(self, region: typing.SupportsInt | typing.SupportsIndex, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Cauchy-Darstellung des inneren Gebiets (M x 8); ausserhalb des Gebiets null
        """
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> LayeredResult:
        ...
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> LayeredResult:
        """
        beliebige Anregung: b = Spur auf exterior_mesh
        """
    def surface_begin(self, s: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    @property
    def T(self) -> LayeredTransmissionOperator:
        ...
    @property
    def exterior_medium(self) -> Medium:
        ...
    @property
    def exterior_mesh(self) -> TriangleMesh:
        """
        Rand des Aussenraums (aeussere Flaechen aller Koerper)
        """
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def mesh(self) -> TriangleMesh:
        """
        alle Flaechen
        """
    @property
    def near_pairs(self) -> int:
        ...
    @property
    def near_seconds(self) -> float:
        ...
class ThinBody:
    """
    Koerper mit duennen Schichten (eine Referenzflaeche)
    """
    core: Medium
    surface: TriangleMesh
    def __init__(self, surface: TriangleMesh, core: Medium, coatings: collections.abc.Sequence[Coating] = [], inner_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> None:
        ...
    @property
    def coatings(self) -> list[Coating]:
        ...
    @coatings.setter
    def coatings(self, arg1: collections.abc.Sequence[Coating]) -> None:
        ...
    @property
    def inner_fraction(self) -> float:
        ...
    @inner_fraction.setter
    def inner_fraction(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class ThinLayerScatteringProblem:
    """
    Duennschicht-Naeherung (Dirac-Form 2. Ordnung)
    """
    @typing.overload
    def __init__(self, surface: TriangleMesh, core: Medium, coatings: collections.abc.Sequence[Coating], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., inner_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.0, hmatrix: HMatrixParams = ..., entries: EntryParams = ..., model: ThinLayerModel = ThinLayerModel.Dirac2Fit) -> None:
        ...
    @typing.overload
    def __init__(self, bodies: collections.abc.Sequence[ThinBody], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., model: ThinLayerModel = ThinLayerModel.Dirac2Fit) -> None:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        T_eff x
        """
    def body_begin(self, b: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    def precondition(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> LayeredResult:
        ...
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def mesh(self) -> TriangleMesh:
        ...
class TwoPortBody:
    """
    Koerper fuer das Zweitor: Flaechen Gamma_0 (Kern) ... Gamma_L (aussen)
    """
    core: Medium
    def __init__(self, surfaces: collections.abc.Sequence[TriangleMesh], core: Medium, layers: collections.abc.Sequence[Coating]) -> None:
        ...
    @property
    def layers(self) -> list[Coating]:
        ...
    @layers.setter
    def layers(self, arg1: collections.abc.Sequence[Coating]) -> None:
        ...
    @property
    def surfaces(self) -> list[TriangleMesh]:
        ...
    @surfaces.setter
    def surfaces(self, arg1: collections.abc.Sequence[TriangleMesh]) -> None:
        ...
class TwoPortLayerProblem:
    """
    Schichten als Zweitor (S-Matrix-Formulierung), beliebige Dicke
    """
    @staticmethod
    def layer_surfaces(core_surface: TriangleMesh, layers: collections.abc.Sequence[Coating]) -> list[TriangleMesh]:
        """
        Parallelflaechen Gamma_0 ... Gamma_L zu den Schichtdicken
        """
    @typing.overload
    def __init__(self, core_surface: TriangleMesh, outer_surface: TriangleMesh, core: Medium, layer: Medium, d: typing.SupportsFloat | typing.SupportsIndex, omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., options: TwoPortOptions = ...) -> None:
        """
        eine Schicht
        """
    @typing.overload
    def __init__(self, surfaces: collections.abc.Sequence[TriangleMesh], core: Medium, layers: collections.abc.Sequence[Coating], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., options: TwoPortOptions = ...) -> None:
        """
        Mehrfachschichten (Flaechen von innen nach aussen)
        """
    @typing.overload
    def __init__(self, bodies: collections.abc.Sequence[TwoPortBody], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., options: TwoPortOptions = ...) -> None:
        """
        mehrere Koerper
        """
    def __len__(self) -> int:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def input_layers(self, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        ...
    def layers(self, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        """
        Zahl der Schichten nach der Unterteilung
        """
    def poles(self, l: typing.SupportsInt | typing.SupportsIndex = 0, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        ...
    def precondition(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> LayeredResult:
        ...
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> LayeredResult:
        """
        einfallende Spur auf outer_mesh; Aussenspur = r.h[:8 N]
        """
    def use_gcrodr(self, k: typing.SupportsInt | typing.SupportsIndex = 20, m: typing.SupportsInt | typing.SupportsIndex = 80) -> None:
        ...
    def use_recycling(self, max_recycle: typing.SupportsInt | typing.SupportsIndex = 120) -> None:
        ...
    @property
    def bodies(self) -> int:
        ...
    @property
    def mean_inner_iterations(self) -> float:
        ...
    @property
    def outer_mesh(self) -> TriangleMesh:
        """
        Vereinigung der Aussenflaechen
        """
    @property
    def recycled(self) -> int:
        ...
    @property
    def unknowns(self) -> int:
        ...
class PlaneWaveIncidence:
    """
    Wellenzahl und Helizitaetskanal einer ebenen Welle
    """
    @property
    def k(self) -> complex:
        ...
    @property
    def proj(self) -> int:
        """
        +1 (P+), -1 (P-), 0 (achiral)
        """
class IncidentField:
    """
    einfallendes Feld (ebene Welle, Dipol, Strahl)
    """
    @staticmethod
    def __add__(a, b):
        ...
    @staticmethod
    def __mul__(a, c):
        ...
    @staticmethod
    def __neg__(a):
        ...
    @staticmethod
    def __radd__(a, b):
        ...
    @staticmethod
    def __rmul__(a, c):
        ...
    @staticmethod
    def __sub__(a, b):
        ...
    def eval(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> tuple:
        """
        (E, H) an einem Punkt (3,) oder an Punkten (M, 3)
        """
    def project(self, mesh: TriangleMesh, medium: Medium, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Spur sqrt(eps) E + I sqrt(mu) H auf dem Netz (rechte Seite fuer solve_rhs)
        """
    @property
    def reference_C(self) -> float:
        ...
    @property
    def reference_E2(self) -> float:
        ...
class PlaneWaveField(IncidentField):
    def __init__(self, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> None:
        ...
class ZeroField(IncidentField):
    """
    kein einfallendes Feld (nur Streufeld)
    """
    def __init__(self) -> None:
        ...
class DipoleField(IncidentField):
    """
    elektrischer (und magnetischer) Dipol
    """
    def __init__(self, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ...) -> None:
        ...
    @property
    def md(self) -> _CVec3Like:
        ...
    @property
    def p(self) -> _CVec3Like:
        ...
    @property
    def position(self) -> _Vec3Like:
        ...
class BeamField(IncidentField):
    """
    Strahl als Winkelspektrum, Leistung 1
    """
    @staticmethod
    def focused(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, focus: _Vec3Like, NA: typing.SupportsFloat | typing.SupportsIndex, f0: typing.SupportsFloat | typing.SupportsIndex, pupil_pol: _CVec3Like, ntheta: typing.SupportsInt | typing.SupportsIndex = 40, nphi: typing.SupportsInt | typing.SupportsIndex = 80) -> BeamField:
        """
        fokussierter Strahl nach Richards-Wolf (NA, Fuellfaktor f0, Pupillenpolarisation)
        """
    @staticmethod
    def gaussian(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, focus: _Vec3Like, w0: typing.SupportsFloat | typing.SupportsIndex, pol: _CVec3Like, ntheta: typing.SupportsInt | typing.SupportsIndex = 40, nphi: typing.SupportsInt | typing.SupportsIndex = 80) -> BeamField:
        """
        Gaussstrahl mit Taille w0
        """
    def poynting_flux(self, dz: typing.SupportsFloat | typing.SupportsIndex, half_width: typing.SupportsFloat | typing.SupportsIndex, ng: typing.SupportsInt | typing.SupportsIndex) -> float:
        """
        Poynting-Fluss durch die Ebene z = z_f + dz (Pruefung der Normierung)
        """
    @property
    def components(self) -> int:
        ...
    @property
    def power(self) -> float:
        ...
class NearFieldOperator:
    """
    Nahfeldoperator als rechteckige H-Matrix (Punkte x Dreiecke)
    """
    def __init__(self, mesh: TriangleMesh, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], hmatrix: HMatrixParams = ...) -> None:
        ...
    def apply(self, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Streufeld-Multivektoren (M, 8)
        """
    @property
    def stats(self) -> HStats:
        ...
class NearFieldEvaluator:
    """
    Feldauswerter fuer Kraefte und Gradienten: haelt eigene Kopien von Netz und Spur. Aufruf mit Punkten (M, 3)
    liefert dasselbe dict wie exterior_near_field.
    """
    def __call__(self, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> dict:
        ...
class DipoleRates:
    """
    Zerfallsraten relativ zum freien Dipol
    """
    too_close: bool
    def __init__(self) -> None:
        ...
    def __repr__(self) -> str:
        ...
    @property
    def distance(self) -> float:
        ...
    @distance.setter
    def distance(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def glum(self) -> float:
        ...
    @glum.setter
    def glum(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def glum_free(self) -> float:
        ...
    @glum_free.setter
    def glum_free(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def nonradiative(self) -> float:
        ...
    @nonradiative.setter
    def nonradiative(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def quantum_yield(self) -> float:
        """
        radiative / total (intrinsische Quantenausbeute 1)
        """
    @property
    def rad_minus(self) -> float:
        ...
    @rad_minus.setter
    def rad_minus(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def rad_plus(self) -> float:
        ...
    @rad_plus.setter
    def rad_plus(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def radiative(self) -> float:
        ...
    @radiative.setter
    def radiative(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def total(self) -> float:
        ...
    @total.setter
    def total(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class DipolePolarizability:
    """
    Polarisierbarkeiten A_e, A_m, A_c (duale Groessen)
    """
    def __init__(self, Ae: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = 0j, Am: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = 0j, Ac: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex = 0j) -> None:
        ...
    @property
    def Ac(self) -> complex:
        ...
    @Ac.setter
    def Ac(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def Ae(self) -> complex:
        ...
    @Ae.setter
    def Ae(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def Am(self) -> complex:
        ...
    @Am.setter
    def Am(self, arg0: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class FieldGradient:
    """
    E, H und Gradienten dE[i, j] = d_i E_j
    """
    def __init__(self) -> None:
        ...
    @property
    def E(self) -> _CVec3Like:
        ...
    @property
    def H(self) -> _CVec3Like:
        ...
    @property
    def dE(self) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    @property
    def dH(self) -> numpy.typing.NDArray[numpy.complex128]:
        ...
class LinearKernelEntries:
    """
    Eintragsauswertung des Cauchy-Operators fuer unstetig lineare Dichten: je Elementpaar 3 x 3 Formfunktionen x 4
    Kernkomponenten (Skalar + Vektor). block(i, j) in der je Element orthonormierten Basis psi, lambda_block(i, j) in den
    baryzentrischen Koordinaten. Summe ueber die Formfunktionen = KernelEntries. Haelt das Netz am Leben.
    """
    def S(self, t: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.float64]:
        """
        psi_a = sum_k S[a, k] lambda_k
        """
    def __init__(self, mesh: TriangleMesh, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, params: EntryParams = ...) -> None:
        ...
    def __len__(self) -> int:
        ...
    def block(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        """
        psi-Basis, Form (3, 3, 4): [a, b, c]
        """
    def lambda_block(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        """
        baryzentrische Basis lambda, Form (3, 3, 4)
        """
    @property
    def near_pairs(self) -> int:
        ...
class LinearCauchyOperator(BoundaryOperator):
    """
    Cauchy-Operator fuer lineare Dichten (24 N)
    """
    def __init__(self, mesh: TriangleMesh, H: KernelHMatrix) -> None:
        ...
class LinearScatteringProblem:
    """
    Streuproblem mit unstetig linearen Dichten auf ebenen Dreiecken (24 Unbekannte je Dreieck), sonst wie ScatteringProblem:
    ein oder mehrere Koerper (auch chiral), achirales Aussenmedium, ebene Wellen und beliebige rechte Seiten (Laenge 24 N).
    Auf ebenen Elementen allein bringt das an glatten Koerpern keinen Gewinn (der Geometriefehler dominiert,
    docs/results_curved.md); es ist die Grundlage der gekruemmten Elemente.
    """
    @typing.overload
    def __init__(self, bodies: collections.abc.Sequence[TriangleMesh], media: collections.abc.Sequence[Medium], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ...) -> None:
        ...
    @typing.overload
    def __init__(self, body: TriangleMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ...) -> None:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> PlaneWaveResult:
        ...
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> PlaneWaveResult:
        ...
    @property
    def T(self) -> TransmissionOperator:
        ...
    @property
    def body_begin(self) -> list[int]:
        ...
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def mesh(self) -> TriangleMesh:
        ...
    @property
    def near_pairs(self) -> int:
        ...
    @property
    def unknowns(self) -> int:
        ...
class QuadraticMesh:
    """
    Quadratische (gekruemmte) Dreieckselemente wie Gmsh ElementOrder 2: die Ecken des ebenen Netzes (flat) und je Element die
    Kantenmitten M_01, M_12, M_20 (midpoints, Form (N, 3, 3)) auf der Flaeche. Erzeugt mit quadratic_icosphere,
    make_quadratic_sphere oder make_quadratic(mesh, project) mit einer Funktion, die die Sehnenmitte auf die Flaeche abbildet.
    """
    def __init__(self, flat: TriangleMesh, midpoints: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> None:
        """
        aus ebenem Netz und Kantenmitten; benachbarte Elemente muessen dieselben Mitten verwenden
        """
    def __len__(self) -> int:
        ...
    def __repr__(self) -> str:
        ...
    def normal(self, t: typing.SupportsInt | typing.SupportsIndex, lam: _Vec3Like) -> _Vec3Like:
        ...
    def point(self, t: typing.SupportsInt | typing.SupportsIndex, lam: _Vec3Like) -> _Vec3Like:
        """
        Punkt X(lambda) des Elements t (baryzentrische Parameter)
        """
    def volume(self, sub: typing.SupportsInt | typing.SupportsIndex = 3) -> float:
        ...
    @property
    def areas(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        Flaechen der gekruemmten Elemente
        """
    @property
    def bulge(self) -> numpy.typing.NDArray[numpy.float64]:
        """
        Abstand der Kantenmitten von den Sehnenmitten
        """
    @property
    def flat(self) -> TriangleMesh:
        """
        ebenes Netz (Ecken, Konnektivitaet), Kopie
        """
    @property
    def midpoints(self) -> numpy.typing.NDArray[numpy.float64]:
        ...
    @property
    def unknowns(self) -> int:
        ...
class CurvedNearParams:
    """
    Nahquadratur gekruemmter Elemente fuer nahe, getrennte Paare. Voreinstellung (v0.52): Singularitaetssubtraktion am
    Tangentialdreieck, Gauss 5 x 5 an den Blaettern (outer_rule = correction_rule = 5), Kriterien 1,5/1,5 (Fehler 0,6-2,6e-6,
    3-mal schneller als v0.49). Schnell: Regeln 4, Kriterien 1.0 (Fehler 2,5-4e-5). outer_rule/correction_rule = 0: Dunavant 7
    (v0.49 mit 0,3/0,3). subtract = False: doppelt adaptiv (outer_ratio, inner_ratio) als Referenz.
    """
    def __copy__(self) -> CurvedNearParams:
        ...
    def __deepcopy__(self, memo: dict) -> CurvedNearParams:
        ...
    def __init__(self, **kwargs) -> None:
        """
        Alle Felder sind optional und werden als Schluesselwortargumente gesetzt.
        """
    def __repr__(self) -> str:
        ...
    def copy(self) -> CurvedNearParams:
        """
        Kopie
        """
    @property
    def adapt_to_boundary(self) -> bool:
        """
        duenne Schichten (v0.62): Randabstand fuer Teilstuecke auf einer Seite der Flaeche, Abstaende zur gekruemmten Flaeche
        """
    @adapt_to_boundary.setter
    def adapt_to_boundary(self, arg0: bool) -> None:
        ...
    @property
    def correction_ratio(self) -> float:
        """
        mit Subtraktion: Kriterium fuer den Rest
        """
    @correction_ratio.setter
    def correction_ratio(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def correction_rule(self) -> int:
        """
        mit Subtraktion: Blattregel der Korrektur (0 = Dunavant 7, n = Gauss n x n)
        """
    @correction_rule.setter
    def correction_rule(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def inner_depth(self) -> int:
        """
        maximale Halbierungstiefe innen
        """
    @inner_depth.setter
    def inner_depth(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def inner_ratio(self) -> float:
        """
        doppelt adaptiv: inneres Teilstueck, Umkreisradius < inner_ratio * Abstand
        """
    @inner_ratio.setter
    def inner_ratio(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def outer_depth(self) -> int:
        """
        maximale Halbierungstiefe aussen
        """
    @outer_depth.setter
    def outer_depth(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def outer_ratio(self) -> float:
        """
        doppelt adaptiv: aeusseres Teilstueck, Umkreisradius < outer_ratio * Abstand
        """
    @outer_ratio.setter
    def outer_ratio(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def outer_rule(self) -> int:
        """
        mit Subtraktion: Blattregel aussen (0 = Dunavant 7, n = Gauss n x n)
        """
    @outer_rule.setter
    def outer_rule(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def polar_angular(self) -> int:
        """
        Korrektur in Polarkoordinaten: Gauss-Punkte entlang der Kanten
        """
    @polar_angular.setter
    def polar_angular(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def polar_below(self) -> float:
        """
        polar nur fuer Punkte naeher als polar_below * h_max am Element
        """
    @polar_below.setter
    def polar_below(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @property
    def polar_radial(self) -> int:
        """
        Korrektur in Polarkoordinaten (v0.63): Gauss-Punkte radial (0 = adaptiv)
        """
    @polar_radial.setter
    def polar_radial(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @property
    def ss_orders(self) -> typing.Annotated[list[typing.Annotated[list[int], "FixedSize(4)"]], "FixedSize(3)"]:
        """
        Sauter-Schwab [Ecke, Kante, Selbstterm] je Richtung (xi, eta1, eta2, eta3); erste Zahl 0: isotrop mit EntryParams.ss_order
        """
    @ss_orders.setter
    def ss_orders(self, arg0: typing.Annotated[collections.abc.Sequence[typing.Annotated[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], "FixedSize(4)"]], "FixedSize(3)"]) -> None:
        ...
    @property
    def static_split(self) -> bool:
        """
        Nahpaare aus statischen Anteilen und glattem Rest (v0.81; False: direkt wie bis v0.80)
        """
    @static_split.setter
    def static_split(self, arg0: bool) -> None:
        ...
    @property
    def subtract(self) -> bool:
        """
        Singularitaetssubtraktion am Tangentialdreieck (sonst doppelt adaptiv)
        """
    @subtract.setter
    def subtract(self, arg0: bool) -> None:
        ...
    @property
    def subtract_outer_ratio(self) -> float:
        """
        mit Subtraktion: aeusseres Kriterium
        """
    @subtract_outer_ratio.setter
    def subtract_outer_ratio(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class CurvedNearStatic:
    """
    Statische (von k unabhaengige) Nahanteile eines quadratischen Netzes (v0.81): je Nahpaar A_0 ... A_3 aus
    Phi_k n = A_0 - ik A_1 + k^2 A_2 - (ik)^3/2 A_3 + glatter Rest. Einmal je Netz gerechnet; fuer ein Spektrum an
    CurvedScatteringProblem(..., near_static=...) uebergeben (gleiche EntryParams/CurvedNearParams).
    """
    @property
    def elements(self) -> int:
        ...
    @property
    def pairs(self) -> int:
        ...
    @property
    def seconds(self) -> float:
        ...
    @property
    def with_a4(self) -> bool:
        ...
class CurvedNearCache:
    """
    Zwischenspeicher statischer Nahanteile (v0.82): je Netz und Quadraturparametern einmal gerechnet. Fuer ein Spektrum denselben
    Speicher an jedes Problem uebergeben (near_cache=...): CurvedScatteringProblem, CurvedLayeredScatteringProblem,
    CurvedTwoPortProblem. Ab der zweiten Wellenlaenge entfaellt die Nahquadratur.
    """
    def __init__(self) -> None:
        ...
    def __len__(self) -> int:
        ...
    def clear(self) -> None:
        ...
    def get(self, mesh: QuadraticMesh, entries: EntryParams = ..., near: CurvedNearParams = ...) -> CurvedNearStatic:
        """
        vorhandene oder neu gerechnete Anteile
        """
    @property
    def hits(self) -> int:
        ...
    @property
    def misses(self) -> int:
        ...
    @property
    def seconds(self) -> float:
        ...
class CurvedKernelEntries:
    """
    Eintraege gekruemmter Elemente: je Elementpaar (3, 3, 7), Komponenten [1, e1, e2, e3, e12, e13, e23]
    """
    def __init__(self, mesh: QuadraticMesh, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, params: EntryParams = ..., near: CurvedNearParams = ...) -> None:
        ...
    def block(self, i: typing.SupportsInt | typing.SupportsIndex, j: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    @property
    def near_pairs(self) -> int:
        ...
    @property
    def near_seconds(self) -> float:
        ...
class CurvedHMatrix:
    def __init__(self, entries: CurvedKernelEntries, params: HMatrixParams = ...) -> None:
        ...
    @property
    def stats(self) -> HStats:
        ...
class CurvedCauchyOperator(BoundaryOperator):
    def __init__(self, mesh: QuadraticMesh, H: CurvedHMatrix) -> None:
        ...
class CurvedScatteringProblem:
    """
    Streuproblem auf quadratischen (gekruemmten) Elementen mit unstetig linearen Dichten (24 Unbekannte je Element): ein oder
    mehrere Koerper (auch chiral), achirales Aussenmedium. Kugel mit 320 Elementen: Fehler gegen Mie etwa 0,01 % (eben,
    konstant: 5,7 % bei Glas, 7,3 % bei Gold); Konvergenz etwa O(h^4) (docs/results_curved.md).
    """
    @typing.overload
    def __init__(self, bodies: collections.abc.Sequence[QuadraticMesh], media: collections.abc.Sequence[Medium], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., near: CurvedNearParams = ..., near_static: CurvedNearStatic = None, near_cache: CurvedNearCache = None) -> None:
        ...
    @typing.overload
    def __init__(self, body: QuadraticMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., near: CurvedNearParams = ..., near_static: CurvedNearStatic = None, near_cache: CurvedNearCache = None) -> None:
        ...
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> PlaneWaveResult:
        ...
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> PlaneWaveResult:
        ...
    @property
    def body_begin(self) -> list[int]:
        ...
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def mesh(self) -> QuadraticMesh:
        ...
    @property
    def near_seconds(self) -> float:
        ...
    @property
    def near_static(self) -> CurvedNearStatic:
        """
        statische Nahanteile der Vereinigung aller Koerper (fuer weitere Wellenlaengen; v0.81)
        """
    @property
    def unknowns(self) -> int:
        ...
class CurvedLayeredGeometry:
    """
    Grenzflaechengraph aus quadratischen Flaechen (wie LayeredGeometry): geschlossene Flaechen, je mit Innen- und Aussengebiet;
    Gebiet 0 ist der Aussenraum.
    """
    def __init__(self, exterior: Medium = ...) -> None:
        ...
    def add_body(self, surface: QuadraticMesh, inner: Medium, parent: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        """
        homogener Koerper; gibt sein Gebiet zurueck
        """
    def add_coated_body(self, surface: QuadraticMesh, core: Medium, coatings: collections.abc.Sequence[Coating], outward: bool = True, parent: typing.SupportsInt | typing.SupportsIndex = 0) -> list[int]:
        """
        beschichteter Koerper, Schichten von innen nach aussen (Parallelflaechen, offset_surface)
        """
    def add_layered_body(self, surfaces_outer_first: collections.abc.Sequence[QuadraticMesh], media: collections.abc.Sequence[Medium], parent: typing.SupportsInt | typing.SupportsIndex = 0) -> list[int]:
        """
        verschachtelte Flaechen von aussen nach innen
        """
    def add_region(self, medium: Medium) -> int:
        """
        neues Gebiet; gibt seinen Index zurueck
        """
    def add_surface(self, mesh: QuadraticMesh, inside: typing.SupportsInt | typing.SupportsIndex, outside: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Flaeche zwischen zwei Gebieten
        """
    def add_thin_coated_body(self, surface: QuadraticMesh, core: Medium, coatings: collections.abc.Sequence[Coating], inner_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.0, parent: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        """
        Koerper mit duennen Schichten erster Ordnung auf einer Flaeche (v0.73); gibt das Gebiet des Kerns zurueck
        """
    def add_thin_coating(self, surface: typing.SupportsInt | typing.SupportsIndex, coatings: collections.abc.Sequence[Coating], inner_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> None:
        """
        duenne Schichten auf einer Flaeche in der Naeherung erster Ordnung (v0.73, chiral seit v0.75; von innen nach aussen)
        """
    @property
    def elements(self) -> int:
        ...
    @property
    def inside(self) -> list[int]:
        ...
    @property
    def outside(self) -> list[int]:
        ...
    @property
    def region_medium(self) -> list[Medium]:
        ...
    @property
    def surfaces(self) -> list[QuadraticMesh]:
        ...
    @property
    def thin(self) -> list[list[Coating]]:
        ...
class CurvedLayeredTransmissionOperator:
    def __len__(self) -> int:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def precondition(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
class CurvedLayeredScatteringProblem:
    """
    Geschichtete und beschichtete Koerper auf gekruemmten Elementen (v0.62). Goldkern mit Glasschale, 2 x 1280 Elemente: sigma_ext
    gegen Aden-Kerker 2e-6 (d = 0,2) bis 2,5e-5 (duenne Schichten bis d = 0,01), die Wirkung der Schicht direkt gegen die Rechnung
    ohne Schicht auf 2e-4 (konstante Dichten 0,3-0,9 % bzw. 1-2 % gegen eine neutrale Vergleichsrechnung). Duenne Schichten
    kosten Aufbauzeit (d = 0,01, 2 x 1280 Elemente: etwa 160 s mit 12 Threads; v0.62: 440 s).
    """
    def __init__(self, geometry: CurvedLayeredGeometry, omega: typing.SupportsFloat | typing.SupportsIndex, hmatrix: HMatrixParams = ..., entries: EntryParams = ..., near: CurvedNearParams = ..., near_cache: CurvedNearCache = None) -> None:
        ...
    def dipole_field_evaluator(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., options: NearFieldOptions = ...) -> NearFieldEvaluator:
        """
        Feldauswerter bei Dipolanregung (Dipol in beliebigem Gebiet)
        """
    def dipole_near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        Gesamtfeld bei Dipolanregung an beliebigen Punkten (enhancement = |E|^2)
        """
    def dipole_rates(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., ntheta: typing.SupportsInt | typing.SupportsIndex = 40) -> DipoleRates:
        """
        Zerfallsraten relativ zum freien Dipol im Medium des Quellgebiets (strahlend: Fernfeld im Aussenraum)
        """
    def dipole_rhs(self, r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ...) -> tuple[numpy.typing.NDArray[numpy.complex128], int]:
        """
        rechte Seite aller Flaechen (24 N) und Quellgebiet
        """
    def emitter_force(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., delta: typing.SupportsFloat | typing.SupportsIndex = 0.001) -> _Vec3Like:
        """
        Kraft auf den Emitter (nur Streufeld; auch im chiralen Quellgebiet, v0.72)
        """
    def exterior_trace(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Gesamtspur auf exterior_mesh aus den Spuren aller Flaechen (fuer Nahfeld und Kraefte; v0.65)
        """
    def field_evaluator(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], incident: IncidentField, source_region: typing.SupportsInt | typing.SupportsIndex, options: NearFieldOptions = ...) -> NearFieldEvaluator:
        """
        allgemein: Quelle im Gebiet source_region, b = rechte Seite aller Flaechen
        """
    def locate(self, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.int32]:
        """
        Gebiet je Punkt (0 = Aussenraum)
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], d: _Vec3Like, p: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        Gesamtfeld an beliebigen Punkten, auch in Kernen und Schichten, bei Anregung durch eine ebene Welle (v0.66)
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], incident: IncidentField, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        dasselbe fuer ein einfallendes Feld des Kerns; b = Spur auf exterior_mesh
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], incident: typing.Any, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        dasselbe fuer ein einfallendes Feld aus Python (fields(x) -> (E, H)); b = incident.project(exterior_mesh, exterior_medium)
        """
    def plane_wave_evaluator(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], d: _Vec3Like, p: _CVec3Like, options: NearFieldOptions = ...) -> NearFieldEvaluator:
        """
        Feldauswerter (Gesamtfeld ueberall) fuer eine ebene Welle; Koerper fuer force_on_offset: exterior_mesh.flat
        """
    def radiated_momentum(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., ntheta: typing.SupportsInt | typing.SupportsIndex = 32) -> _Vec3Like:
        """
        abgestrahlter Impuls je Helizitaetskanal (Impulsbilanz)
        """
    def region_representation(self, region: typing.SupportsInt | typing.SupportsIndex, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Cauchy-Darstellung des inneren Gebiets (M x 8 Multivektorkoeffizienten); ausserhalb des Gebiets null (Pruefung)
        """
    def solve_dipole(self, r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., options: SolveOptions = ...) -> LayeredResult:
        """
        Dipol in einem beliebigen achiralen Gebiet (Schicht, Kern, Aussenraum; v0.67)
        """
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> LayeredResult:
        ...
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> LayeredResult:
        """
        beliebige Anregung (v0.65): b = Spur des einfallenden Feldes auf exterior_mesh (z. B. project_incident_curved)
        """
    def surface_begin(self, s: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    @property
    def T(self) -> CurvedLayeredTransmissionOperator:
        ...
    @property
    def exterior_medium(self) -> Medium:
        ...
    @property
    def exterior_mesh(self) -> QuadraticMesh:
        """
        Rand des Aussenraums (aeussere Flaechen aller Koerper; v0.65)
        """
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def mesh(self) -> QuadraticMesh:
        """
        alle Flaechen
        """
    @property
    def near_seconds(self) -> float:
        ...
    @property
    def unknowns(self) -> int:
        ...
class CurvedTwoPortBody:
    """
    Koerper fuer das gekruemmte Zweitor: Flaechen Gamma_0 (Kern) ... Gamma_L (aussen)
    """
    core: Medium
    def __init__(self, surfaces: collections.abc.Sequence[QuadraticMesh], core: Medium, layers: collections.abc.Sequence[Coating]) -> None:
        ...
    @property
    def layers(self) -> list[Coating]:
        ...
    @layers.setter
    def layers(self, arg1: collections.abc.Sequence[Coating]) -> None:
        ...
    @property
    def surfaces(self) -> list[QuadraticMesh]:
        ...
    @surfaces.setter
    def surfaces(self, arg1: collections.abc.Sequence[QuadraticMesh]) -> None:
        ...
class CurvedTwoPortProblem:
    """
    Beschichtete Koerper als Zweitor auf gekruemmten Elementen (v0.76): E_2 nur auf der Aussenflaeche, E_1 nur auf der
    Kernflaeche, jede Schicht ueber u_top - u_bot = tanh(d B_G / 2)(u_top + u_bot) mit der Galerkin-Matrix B_G des Erzeugers
    d_nu F = B F (Kantenterme der zentralen Flussform). Keine Nahquadratur zwischen dicht liegenden Flaechen; beliebige Dicke
    (dicke Schichten werden nach der Kruemmung unterteilt, TwoPortOptions.split).
    """
    @staticmethod
    def layer_surfaces(core_surface: QuadraticMesh, layers: collections.abc.Sequence[Coating]) -> list[QuadraticMesh]:
        """
        Parallelflaechen Gamma_0 ... Gamma_L zu den Schichtdicken
        """
    @typing.overload
    def __init__(self, core_surface: QuadraticMesh, core: Medium, layers: collections.abc.Sequence[Coating], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., near: CurvedNearParams = ..., options: TwoPortOptions = ..., near_cache: CurvedNearCache = None) -> None:
        """
        ein Koerper, Schichtflaechen als Parallelflaechen der Kernflaeche
        """
    @typing.overload
    def __init__(self, bodies: collections.abc.Sequence[CurvedTwoPortBody], omega: typing.SupportsFloat | typing.SupportsIndex, outer: Medium = ..., hmatrix: HMatrixParams = ..., entries: EntryParams = ..., near: CurvedNearParams = ..., options: TwoPortOptions = ..., near_cache: CurvedNearCache = None) -> None:
        """
        Koerper mit eigenen Flaechen (z. B. konzentrische quadratic_icosphere)
        """
    def __len__(self) -> int:
        ...
    def apply(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def dipole_field_evaluator(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., options: NearFieldOptions = ...) -> NearFieldEvaluator:
        """
        Feldauswerter bei Dipolanregung (Dipol aussen oder im Kern)
        """
    def dipole_near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        Gesamtfeld bei Dipolanregung an beliebigen Punkten (enhancement = |E|^2)
        """
    def dipole_rates(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., ntheta: typing.SupportsInt | typing.SupportsIndex = 40) -> DipoleRates:
        """
        Zerfallsraten relativ zum freien Dipol im Medium des Quellgebiets (strahlend: Fernfeld im Aussenraum)
        """
    def dipole_rhs(self, r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ...) -> tuple[numpy.typing.NDArray[numpy.complex128], int]:
        """
        rechte Seite (Laenge unknowns) und Quellgebiet
        """
    def emitter_force(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., delta: typing.SupportsFloat | typing.SupportsIndex = 0.001) -> _Vec3Like:
        """
        Kraft auf den Emitter (nur Streufeld; auch im chiralen Quellgebiet)
        """
    def exterior_trace(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Gesamtspur auf exterior_mesh (fuer exterior_near_field_curved und die Kraftfunktionen)
        """
    def field_evaluator(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], incident: IncidentField, options: NearFieldOptions = ...) -> NearFieldEvaluator:
        """
        Feldauswerter fuer ein einfallendes Feld des Kerns im Aussenraum; b = Spur auf exterior_mesh
        """
    def input_layers(self, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        ...
    def layers(self, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        """
        Zahl der Schichten nach der Unterteilung
        """
    def locate(self, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.int32]:
        """
        Gebiet je Punkt: 0 aussen, region_base(b) Kern, region_base(b) + 1 + i Schicht i
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], d: _Vec3Like, p: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        Gesamtfeld an beliebigen Punkten, auch in Kern und Schichten (ebene Welle; dict wie exterior_near_field_curved und 'region')
        """
    @typing.overload
    def near_field(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], incident: IncidentField, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
        """
        dasselbe fuer ein einfallendes Feld des Kerns; b = Spur auf exterior_mesh
        """
    def plane_wave_evaluator(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], d: _Vec3Like, p: _CVec3Like, options: NearFieldOptions = ...) -> NearFieldEvaluator:
        """
        Feldauswerter (Gesamtfeld ueberall) fuer eine ebene Welle; Koerper fuer force_on_offset: exterior_mesh.flat
        """
    def poles(self, l: typing.SupportsInt | typing.SupportsIndex = 0, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        ...
    def precondition(self, x: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
        ...
    def radiated_momentum(self, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., ntheta: typing.SupportsInt | typing.SupportsIndex = 32) -> _Vec3Like:
        """
        abgestrahlter Impuls je Helizitaetskanal (Impulsbilanz)
        """
    def region_base(self, b: typing.SupportsInt | typing.SupportsIndex = 0) -> int:
        """
        Gebiet des Kerns von Koerper b
        """
    def region_medium(self, r: typing.SupportsInt | typing.SupportsIndex) -> Medium:
        ...
    def region_representation(self, region: typing.SupportsInt | typing.SupportsIndex, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> numpy.typing.NDArray[numpy.complex128]:
        """
        Cauchy-Darstellung von Kern oder Schicht (M x 8); ausserhalb des Gebiets null bis auf Diskretisierungs- und Modellfehler
        """
    def solve_dipole(self, r0: _Vec3Like, p: _CVec3Like, md: _CVec3Like = ..., options: SolveOptions = ...) -> LayeredResult:
        """
        Dipol aussen, im Kern oder in einer Schicht (v0.78)
        """
    def solve_full(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> LayeredResult:
        """
        beliebige rechte Seite der Laenge unknowns (z. B. dipole_rhs)
        """
    def solve_plane_wave(self, d: _Vec3Like, p: _CVec3Like, options: SolveOptions = ...) -> LayeredResult:
        ...
    def solve_rhs(self, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], options: SolveOptions = ...) -> LayeredResult:
        """
        einfallende Spur auf exterior_mesh (z. B. project_incident_curved); Aussenspur = r.h[:24 N]
        """
    def spectral_radius(self, l: typing.SupportsInt | typing.SupportsIndex = 0, b: typing.SupportsInt | typing.SupportsIndex = 0) -> float:
        """
        Spektralradius von B_G (Schaetzung)
        """
    @property
    def bodies(self) -> int:
        ...
    @property
    def exterior_medium(self) -> Medium:
        ...
    @property
    def exterior_mesh(self) -> QuadraticMesh:
        """
        Vereinigung der Aussenflaechen
        """
    @property
    def hmatrix_bytes(self) -> float:
        ...
    @property
    def mean_inner_iterations(self) -> float:
        ...
    @property
    def precond_steps(self) -> int:
        """
        innere Schritte des Vorkonditionierers (0: nur lokal; v0.80)
        """
    @property
    def regions(self) -> int:
        ...
    @property
    def unknowns(self) -> int:
        ...
def _make_material(spec: str, data_dir: str) -> Material:
    ...
def _project_samples(mesh: TriangleMesh, E: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], H: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Spur sqrt(eps) E + I sqrt(mu) H aus Feldwerten an den Punkten von _quadrature_points
    """
def _project_samples_curved(mesh: QuadraticMesh, E: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], H: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Spur (24 N) aus Feldwerten an den Quadraturpunkten
    """
def _quadrature_points(mesh: TriangleMesh, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.float64]:
    """
    Quadraturpunkte der Projektion (N q, 3), dreiecksweise
    """
def _quadrature_points_curved(mesh: QuadraticMesh, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.float64]:
    """
    Quadraturpunkte der Projektion auf gekruemmte Elemente (N q, 3), elementweise
    """
def blade_grade(b: typing.SupportsInt | typing.SupportsIndex) -> int:
    """
    Grad des Blades mit Bitmaske b
    """
def blade_sign(a: typing.SupportsInt | typing.SupportsIndex, b: typing.SupportsInt | typing.SupportsIndex) -> int:
    """
    Vorzeichen von e_a e_b = s e_(a xor b)
    """
def chiral_dipole_field(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, r0: _Vec3Like, p: _CVec3Like, x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], md: _CVec3Like = ...) -> tuple:
    """
    (E, H) des Dipols im Pasteur-Medium (v0.69; chi = 0 wie dipole_field)
    """
def circular_polarization(d: _Vec3Like, s: typing.SupportsInt | typing.SupportsIndex) -> _CVec3Like:
    """
    p = u + i s v mit (u, v, d) rechtshaendig
    """
def curved_layered_near_params() -> CurvedNearParams:
    """
    Nahquadratur fuer geschichtete Koerper auf gekruemmten Elementen (adapt_to_boundary = True)
    """
def curved_near_field_options() -> NearFieldOptions:
    """
    Voreinstellung der Nahfeldauswertung gekruemmter Elemente: H-Matrix ab 4000 Punkten, eps = 1e-6 (eben 2000 Punkte, 1e-4)
    """
def curved_near_static(mesh: QuadraticMesh, entries: EntryParams = ..., near: CurvedNearParams = ..., with_a4: bool = False) -> CurvedNearStatic:
    """
    statische Nahanteile eines Netzes (v0.81); fuer Spektren einmal rechnen und an CurvedScatteringProblem uebergeben
    """
def dipole_field(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, r0: _Vec3Like, p: _CVec3Like, x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], md: _CVec3Like = ...) -> tuple:
    """
    (E, H) des Dipols an einem Punkt oder an Punkten (M, 3)
    """
def dipole_particle_force(g: FieldGradient, alpha: DipolePolarizability, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex) -> _Vec3Like:
    """
    Kraft auf ein kleines (auch chirales) Teilchen in Dipolnaeherung
    """
def dipole_rates(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, r0: _Vec3Like, p: _CVec3Like, ntheta: typing.SupportsInt | typing.SupportsIndex = 40, md: _CVec3Like = ...) -> DipoleRates:
    ...
def distance_to_surface(mesh: TriangleMesh, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], rmax: typing.SupportsFloat | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.float64]:
    """
    kleinster Abstand der Punkte von der Flaeche (hoechstens rmax)
    """
def emitter_force(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, source: DipoleField, delta: typing.SupportsFloat | typing.SupportsIndex) -> _Vec3Like:
    """
    Kraft auf den Emitter (nur Streufeld)
    """
@typing.overload
def exterior_near_field(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
    """
    Gesamtes Nahfeld bei Anregung durch eine ebene Welle; h = Gesamtspur auf der Flaeche zum Aussenraum.
    Gibt ein dict mit E, H (M, 3), inside, too_close (M,), enhancement = |E|^2/|E0|^2 und chirality (M,) zurueck.
    """
@typing.overload
def exterior_near_field(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: IncidentField, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
    """
    allgemeine Anregung: b = Projektion des einfallenden Feldes (incident.project oder project_dipole)
    """
@typing.overload
def exterior_near_field(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: typing.Any, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
    """
    einfallendes Feld aus Python (Objekt mit fields(x) -> (E, H), z. B. CustomField): ein vektorisierter Aufruf je Auswertung
    """
@typing.overload
def exterior_near_field_curved(outer: QuadraticMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
    """
    Gesamtes Nahfeld auf gekruemmten Elementen bei Anregung durch eine ebene Welle; h = Gesamtspur (24 N). dict wie
    exterior_near_field (E, H, inside, too_close, enhancement, chirality). Goldkugel 1280 Elemente: |E|^2 auf 0,05 % (eben 2-6 %).
    Ab options.hmatrix_min_points Punkten (4000) mit H-Matrix (ACA-Toleranz options.eps, Voreinstellung 1e-6; v0.61).
    """
@typing.overload
def exterior_near_field_curved(outer: QuadraticMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: IncidentField, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
    """
    allgemeine Anregung: b = project_incident_curved(outer, incident, medium)
    """
@typing.overload
def exterior_near_field_curved(outer: QuadraticMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: typing.Any, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], options: NearFieldOptions = ...) -> dict:
    """
    einfallendes Feld aus Python (Objekt mit fields(x) -> (E, H), z. B. CustomField); b = incident.project(outer, medium)
    """
def extinction_cross_section(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> float:
    """
    sigma_ext = 4 pi / k Im(conj(p).E_inf(d)) / |p|^2
    """
def extinction_cross_section_curved(mesh: QuadraticMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> float:
    ...
def extinction_cross_section_linear(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> float:
    ...
def extinction_in_medium(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, incidence: PlaneWaveIncidence, d: _Vec3Like, p: _CVec3Like) -> float:
    ...
def far_field(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, xhat: _Vec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> Multivector:
    """
    Fernfeld-Multivektor F_inf(xhat) der Streuspur
    """
def far_field_E(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, directions: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    E_inf = Vektoranteil / sqrt(eps) fuer Richtungen (M, 3)
    """
def far_field_curved(mesh: QuadraticMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, xhat: _Vec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> Multivector:
    ...
def far_field_linear(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, xhat: _Vec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> Multivector:
    ...
@typing.overload
def fields_with_gradients(evaluator: NearFieldEvaluator, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], delta: typing.SupportsFloat | typing.SupportsIndex) -> list[FieldGradient]:
    """
    Felder und Gradienten (zentrale Differenzen)
    """
@typing.overload
def fields_with_gradients(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], delta: typing.SupportsFloat | typing.SupportsIndex, options: NearFieldOptions = ...) -> list[FieldGradient]:
    ...
def fluorescence_enhancement(exc: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], rates: collections.abc.Sequence[DipoleRates], q0: typing.SupportsFloat | typing.SupportsIndex) -> float:
    """
    F/F0 eines fest, aber zufaellig orientierten Emitters
    """
def force_from_far_field(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, sigma_ext: typing.SupportsFloat | typing.SupportsIndex, ntheta: typing.SupportsInt | typing.SupportsIndex = 32) -> _Vec3Like:
    """
    Kraft aus der Impulsbilanz im Fernfeld
    """
def force_from_traces(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, body_begin: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> numpy.typing.NDArray[numpy.float64]:
    """
    Kraft je Koerper (B, 3) aus den Randspuren
    """
@typing.overload
def force_on_offset(evaluator: NearFieldEvaluator, medium: Medium, body: TriangleMesh, delta: typing.SupportsFloat | typing.SupportsIndex) -> _Vec3Like:
    """
    Kraft auf den Koerper ueber die Parallelflaeche im Abstand delta
    """
@typing.overload
def force_on_offset(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, body: TriangleMesh, delta: typing.SupportsFloat | typing.SupportsIndex, options: NearFieldOptions = ...) -> _Vec3Like:
    ...
@typing.overload
def force_on_sphere(evaluator: NearFieldEvaluator, medium: Medium, center: _Vec3Like, R: typing.SupportsFloat | typing.SupportsIndex, ntheta: typing.SupportsInt | typing.SupportsIndex = 32) -> _Vec3Like:
    """
    Kraft auf alles innerhalb der Kugel (Spannungstensor)
    """
@typing.overload
def force_on_sphere(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, center: _Vec3Like, R: typing.SupportsFloat | typing.SupportsIndex, ntheta: typing.SupportsInt | typing.SupportsIndex = 32, options: NearFieldOptions = ...) -> _Vec3Like:
    ...
def forward_amplitude(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> complex:
    """
    Vorwaertsamplitude S(0) (Bohren-Huffman)
    """
def forward_amplitude_in_medium(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, incidence: PlaneWaveIncidence, d: _Vec3Like, p: _CVec3Like) -> complex:
    ...
def forward_amplitude_linear(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> complex:
    ...
def free_dipole_im(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, p: _CVec3Like, md: _CVec3Like = ...) -> tuple[float, float, float]:
    """
    Im[conj(p).E_0 + conj(m).H_0] des freien Dipols (Leistung = omega/2 mal Wert) und Anteile der Helizitaeten +1, -1 (v0.69)
    """
def free_dipole_recoil(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, p: _CVec3Like, md: _CVec3Like = ...) -> _Vec3Like:
    """
    abgestrahlter Impuls je Zeit des freien Dipols (Rueckstoss = -Pi), auch im chiralen Medium (v0.72)
    """
def gmres(A: typing.Any, b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], M: typing.Any = None, tol: typing.SupportsFloat | typing.SupportsIndex = 1e-06, restart: typing.SupportsInt | typing.SupportsIndex = 200, max_iter: typing.SupportsInt | typing.SupportsIndex = 2000) -> tuple[numpy.typing.NDArray[numpy.complex128], GmresResult]:
    """
    Neugestartetes GMRES mit Rechtsvorkonditionierung: loest A x = b. A ist ein TransmissionOperator, ein
    BoundaryOperator oder eine Funktion x -> A x (NumPy-Arrays); M (optional) eine Funktion x -> M x.
    Gibt (x, GmresResult) zurueck.
    """
def group_by_clusters(mesh: TriangleMesh, max_size: typing.SupportsInt | typing.SupportsIndex) -> list[list[int]]:
    """
    Dreiecksgruppen aus Clusterbaumblaettern
    """
def group_by_features(mesh: TriangleMesh, features: FeatureSet, R: typing.SupportsFloat | typing.SupportsIndex) -> list[list[int]]:
    """
    Dreiecksgruppen um Ecken und Kanten
    """
def helicity_part(h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], sigma: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
    """
    P_sigma h
    """
def helicity_projector(sign: typing.SupportsInt | typing.SupportsIndex) -> numpy.typing.NDArray[numpy.complex128]:
    """
    zentraler Helizitaetsprojektor P_pm = (1 +- iI)/2 als (8, 8)-Matrix
    """
def helicity_projector_sign(s: typing.SupportsInt | typing.SupportsIndex) -> int:
    ...
def layered_entry_params() -> EntryParams:
    """
    Voreinstellung fuer geschichtete Koerper (adapt_to_boundary)
    """
def lebedev(npoints: typing.SupportsInt | typing.SupportsIndex) -> tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]:
    """
    Lebedev-Richtungen (1, 6, 14, 26): (Richtungen (n, 3), Gewichte (n,), Summe 1)
    """
def linear_hmatrix(entries: LinearKernelEntries, params: HMatrixParams = ...) -> KernelHMatrix:
    """
    KernelHMatrix mit 3 N Indizes (nur AcaMode.Joint)
    """
def linear_to_constant(mesh: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128]) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Mittelwert je Dreieck als konstante Spur (8 N, Normierung wie ScatteringProblem)
    """
def linear_trace_value(mesh: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], t: typing.SupportsInt | typing.SupportsIndex, x: _Vec3Like) -> Multivector:
    """
    Dichte (Multivektor) im Punkt x des Dreiecks t
    """
def make_cube_graded(L: typing.SupportsInt | typing.SupportsIndex) -> TriangleMesh:
    """
    Wuerfel [-1,1]^3, zu den Kanten gradiert, 48 (L+1)^2 Dreiecke
    """
def make_cube_uniform(n: typing.SupportsInt | typing.SupportsIndex) -> TriangleMesh:
    """
    Wuerfel [-1,1]^3, gleichmaessig, 12 n^2 Dreiecke
    """
def make_icosphere(n: typing.SupportsInt | typing.SupportsIndex, radius: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> TriangleMesh:
    """
    Ikosaederkugel mit 20 n^2 Dreiecken
    """
def make_icosphere_graded(n: typing.SupportsInt | typing.SupportsIndex, pole: _Vec3Like, lam: typing.SupportsFloat | typing.SupportsIndex, radius: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> TriangleMesh:
    """
    Ikosaederkugel, konform zum Pol verdichtet (Elementgroesse am Pol etwa lam h)
    """
def make_quadratic(mesh: TriangleMesh, project: collections.abc.Callable) -> QuadraticMesh:
    """
    Kantenmitten = project(Sehnenmitte), project: Funktion (3,) -> (3,)
    """
def make_quadratic_sphere(mesh: TriangleMesh, center: _Vec3Like, radius: typing.SupportsFloat | typing.SupportsIndex) -> QuadraticMesh:
    """
    Kantenmitten radial auf die Kugel
    """
@typing.overload
def near_field_evaluator(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: IncidentField, options: NearFieldOptions = ...) -> NearFieldEvaluator:
    """
    Feldauswerter fuer beliebige Anregung (Strahl, Dipol, ebene Welle)
    """
@typing.overload
def near_field_evaluator(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: typing.Any, options: NearFieldOptions = ...) -> NearFieldEvaluator:
    """
    Feldauswerter fuer ein einfallendes Feld aus Python (fields(x) wird je Auswertung einmal vektorisiert aufgerufen)
    """
@typing.overload
def near_field_evaluator_curved(outer: QuadraticMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: IncidentField, options: NearFieldOptions = ...) -> NearFieldEvaluator:
    """
    Feldauswerter fuer Kraefte und Gradienten (force_on_sphere, force_on_offset, fields_with_gradients) auf gekruemmten Elementen
    """
@typing.overload
def near_field_evaluator_curved(outer: QuadraticMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, incident: typing.Any, options: NearFieldOptions = ...) -> NearFieldEvaluator:
    """
    Feldauswerter fuer ein einfallendes Feld aus Python auf gekruemmten Elementen
    """
@typing.overload
def offset_surface(mesh: TriangleMesh, d: typing.SupportsFloat | typing.SupportsIndex) -> TriangleMesh:
    """
    Parallelflaeche im Abstand d (d > 0 nach aussen); RuntimeError bei Faltung oder Durchdringung
    """
@typing.overload
def offset_surface(mesh: QuadraticMesh, d: typing.SupportsFloat | typing.SupportsIndex) -> QuadraticMesh:
    """
    Parallelflaeche eines quadratischen Netzes (glatte Flaechen; Ecken und Kantenmitten entlang der gemittelten Normalen)
    """
def omp_threads() -> int:
    """
    Zahl der OpenMP-Threads (1 ohne OpenMP)
    """
def plane_wave_evaluator(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, options: NearFieldOptions = ...) -> NearFieldEvaluator:
    """
    Feldauswerter fuer eine ebene Welle
    """
def plane_wave_incidence(medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like) -> PlaneWaveIncidence:
    """
    ValueError, wenn das Medium chiral und p keine Helizitaetswelle ist
    """
def plane_wave_trace(mesh: TriangleMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    einfallende Spur b wie in solve_plane_wave (chirales Medium: Helizitaetswelle mit k_sigma); Streuspur = h - b
    """
def plane_wave_trace_curved(mesh: QuadraticMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    ...
def plane_wave_trace_linear(mesh: TriangleMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    rechte Seite wie LinearScatteringProblem.solve_plane_wave
    """
def polarizability_from_mie(a1: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, b1: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> DipolePolarizability:
    """
    A_e = 6 pi i a_1 / k^3, A_m = 6 pi i b_1 / k^3
    """
def project_dipole(mesh: TriangleMesh, medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, r0: _Vec3Like, p: _CVec3Like, max_sub: typing.SupportsInt | typing.SupportsIndex = 24, md: _CVec3Like = ...) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Spur des Dipolfeldes, nahe Dreiecke adaptiv unterteilt
    """
def project_incident_curved(mesh: QuadraticMesh, incident: IncidentField, medium: Medium, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Spur eines einfallenden Feldes in der psi-Basis (24 N)
    """
def project_plane_wave(mesh: TriangleMesh, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    L2-Projektion der ebenen Welle sqrt(eps)(p + I d x p) e^(ik d.x)
    """
def project_plane_wave_linear(mesh: TriangleMesh, k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, eps: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, d: _Vec3Like, p: _CVec3Like, sub: typing.SupportsInt | typing.SupportsIndex = 2) -> numpy.typing.NDArray[numpy.complex128]:
    """
    L2-Projektion der ebenen Welle auf die linearen Dichten (24 N)
    """
def project_point_source_curved(mesh: QuadraticMesh, incident: IncidentField, medium: Medium, r0: _Vec3Like, max_sub: typing.SupportsInt | typing.SupportsIndex = 24) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Spur einer Punktquelle (Dipol) am Ort r0, nahe Elemente adaptiv unterteilt (v0.67)
    """
def quadratic_icosphere(n: typing.SupportsInt | typing.SupportsIndex, radius: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> QuadraticMesh:
    """
    Ikosaederkugel mit quadratischen Elementen (20 n^2)
    """
def radiated_momentum(outer: TriangleMesh, h: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], b: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], medium: Medium, omega: typing.SupportsFloat | typing.SupportsIndex, source: DipoleField, ntheta: typing.SupportsInt | typing.SupportsIndex = 32) -> _Vec3Like:
    """
    abgestrahlter Impuls (Impulsbilanz)
    """
def read_gmsh(path: str, scale: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> list:
    """
    Gmsh 2.2/4.1 (ASCII): Liste von (tag, TriangleMesh) je Koerper, nach aussen orientiert
    """
def read_gmsh_quadratic(path: str, scale: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> list:
    """
    Gmsh 2.2/4.1 zweiter Ordnung (6-Knoten-Dreiecke, Mesh.ElementOrder = 2): Liste von (tag, QuadraticMesh), nach aussen orientiert
    """
def require_separated(a: TriangleMesh, b: TriangleMesh, extra: typing.SupportsFloat | typing.SupportsIndex = 0.0, what: str = 'Koerper') -> None:
    """
    RuntimeError, wenn sich die Flaechen beruehren oder durchdringen
    """
def scattered_field(mesh: TriangleMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Streufeld-Multivektoren (M, 8), ein Helizitaetskanal, direkte Summation
    """
def scattered_field_curved(mesh: QuadraticMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Streufeld-Multivektoren (M, 8) aus der Streuspur (24 N); direkte Summation
    """
def scattered_field_curved_hmatrix(mesh: QuadraticMesh, h_scat: typing.Annotated[numpy.typing.ArrayLike, numpy.complex128], k: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64], eps: typing.SupportsFloat | typing.SupportsIndex = 1e-06) -> numpy.typing.NDArray[numpy.complex128]:
    """
    Streufeld wie scattered_field_curved mit einer H-Matrix (v0.61; ACA+ auf dem Dirac-Kern an den Quadraturpunkten, Bloecke sofort
    angewandt): 5120 Elemente x 40 000 Punkte 3,7 s statt 27 s, Fehler etwa 3e-7 bezogen auf max |F_s| bei eps = 1e-6.
    """
def set_num_threads(n: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Zahl der OpenMP-Threads setzen (ohne OpenMP ohne Wirkung)
    """
def signed_volume(mesh: TriangleMesh) -> float:
    """
    Volumen mit Vorzeichen (> 0: nach aussen orientiert)
    """
def stress_dot_normal(E: _CVec3Like, H: _CVec3Like, n: _Vec3Like, medium: Medium) -> _Vec3Like:
    """
    <T>.n (Minkowski, auch chiral)
    """
@typing.overload
def translated(mesh: TriangleMesh, shift: _Vec3Like, scale: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> TriangleMesh:
    """
    x -> scale x + shift
    """
@typing.overload
def translated(mesh: QuadraticMesh, shift: _Vec3Like, scale: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> QuadraticMesh:
    ...
def transmission_map(n: _Vec3Like, inner: Medium, outer: Medium) -> numpy.typing.NDArray[numpy.complex128]:
    """
    J als (8, 8)-Matrix zur Normalen n (Medium 1 innen, Medium 2 aussen)
    """
def winding_number(mesh: TriangleMesh, x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]) -> typing.Any:
    """
    Windungszahl: 1 innen, 0 aussen (Punkt oder Punkte (M, 3))
    """
def write_gmsh22(path: str, bodies: collections.abc.Sequence[TriangleMesh]) -> None:
    """
    Gmsh 2.2 mit physikalischen Gruppen 1, 2, ...
    """
def write_gmsh22_quadratic(path: str, bodies: collections.abc.Sequence[QuadraticMesh]) -> None:
    """
    Gmsh 2.2 zweiter Ordnung, physikalische Gruppen 1, 2, ...
    """
BLADE_NAMES: tuple = ('1', 'e1', 'e2', 'e12', 'e3', 'e13', 'e23', 'e123')
HAS_OPENMP: bool = True
_SOURCE_DATA_DIR: str = '/Users/k/Documents/CliffordBem/CliffordBem/data/materials'
__version__: str
pi: float = 3.141592653589793
