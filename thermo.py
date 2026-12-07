"""Module de calcul thermodynamique pour le cycle de Rankine OTEC à l'ammoniac.

Ce module est totalement indépendant de l'interface Streamlit et utilise CoolProp
avec le backend Peng-Robinson (« PR », comparable à DWSIM) ou le backend de
référence Helmholtz (« HEOS »).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import CoolProp.CoolProp as CP
import numpy as np

# Constantes de conversion d'unités
ATM_TO_PA: float = 101_325.0
KCAL_H_TO_KW: float = 4.184 / 3600.0
KW_TO_KCAL_H: float = 3600.0 / 4.184
KELVIN_OFFSET: float = 273.15

BackendType = Literal["PR", "HEOS"]


class SimulationError(ValueError):
    """Erreur levée lorsque les paramètres d'entrée sont non physiques ou invalides."""


@dataclass(frozen=True)
class CycleInputs:
    """Paramètres d'entrée du cycle de Rankine OTEC à l'ammoniac."""

    backend: BackendType = "PR"
    # Courant 1 (entrée turbine)
    T1_C: float = 20.0
    m_nh3_kg_s: float = 1.0
    # Turbine X-1
    P2_Pa: float = 613_144.93
    eta_turbine: float = 0.75
    # Pompe PUMP-1
    eta_pompe: float = 0.75
    # Eau de surface (source chaude, HX-2)
    T_surf_in_C: float = 25.0
    P_surf_Pa: float = ATM_TO_PA
    m_surf_kg_s: float = 180.7714591
    # Eau profonde (source froide, HX-3)
    T_depth_in_C: float = 5.0
    P_depth_Pa: float = ATM_TO_PA
    m_depth_kg_s: float = 35.3563789
    # Pincement minimal souhaité au condenseur et option DWSIM
    pinch_min_K: float = 1.0
    reproduce_dwsim_depth: bool = False


@dataclass(frozen=True)
class StreamState:
    """État thermodynamique complet d'un courant matière."""

    code: str
    nom: str
    fluide: str
    T_K: float
    P_Pa: float
    m_kg_s: float
    h_kJ_kg: float
    s_kJ_kgK: float
    vapor_fraction: float
    phase: str

    @property
    def T_C(self) -> float:
        """Température en degrés Celsius."""
        return self.T_K - KELVIN_OFFSET

    @property
    def P_atm(self) -> float:
        """Pression en atmosphères normales."""
        return self.P_Pa / ATM_TO_PA

    @property
    def m_g_s(self) -> float:
        """Débit massique en grammes par seconde."""
        return self.m_kg_s * 1000.0


@dataclass(frozen=True)
class EquipmentResults:
    """Résultats énergétiques et vérifications des équipements du procédé."""

    W_turb_kW: float
    W_turb_isentropic_kW: float
    W_pump_kW: float
    W_pump_isentropic_kW: float
    W_net_kW: float
    Q_cond_kW: float
    Q_evap_kW: float
    eta_therm: float
    eta_carnot: float
    carnot_ratio: float
    energy_balance_residual_kW: float
    # Pincements des échangeurs
    pinch_cond_K: float
    pinch_evap_K: float
    m_depth_min_kg_s: float | None
    cp_surf_kJ_kgK: float
    cp_depth_kJ_kgK: float
    # Écarts du Recycle R-1 (courant 1A vs courant 1)
    recycle_dT_K: float
    recycle_dP_Pa: float
    recycle_dh_kJ_kg: float
    recycle_ds_kJ_kgK: float
    # Point de bulle à P1 (pour le tracé exact sur le diagramme T-s)
    T_bubble_P1_C: float
    s_bubble_P1_kJ_kgK: float
    T2s_C: float


@dataclass(frozen=True)
class DiagnosticMessage:
    """Message d'avertissement ou d'information issu des vérifications physiques."""

    niveau: Literal["error", "warning", "info"]
    equipement: str
    message: str


@dataclass(frozen=True)
class CycleResult:
    """Résultat complet de la simulation du cycle OTEC."""

    inputs: CycleInputs
    streams: dict[str, StreamState]
    equipment: EquipmentResults
    diagnostics: list[DiagnosticMessage] = field(default_factory=list)
    saturation_dome: dict[str, list[float]] = field(default_factory=dict)


# Valeurs de référence issues de la simulation DWSIM (Peng-Robinson)
DWSIM_REFERENCE: dict[str, float] = {
    "P1_Pa": 854_616.6,
    "P1_atm": 8.4344,
    "T2_K": 283.150,
    "x2": 0.98468,
    "T3_K": 283.150,
    "T4_K": 283.227,
    "T1A_K": 293.150,
    "W_turb_kW": 32.210,
    "W_turb_kcal_h": 27_695.6,
    "W_pump_kW": 0.5168,
    "W_pump_kcal_h": 444.33,
    "Q_evap_kW": 1275.5,
    "Q_cond_kW": 1243.8,
    "T_surf_out_K": 296.584,
    "T_depth_out_K": 280.193,
    "m_nh3_kg_s": 1.0,
}


def default_inputs() -> CycleInputs:
    """Retourne les paramètres par défaut du cas de référence DWSIM."""
    return CycleInputs()


def _fluid_string(backend: BackendType, fluid: str = "Ammonia") -> str:
    """Construit l'identifiant de fluide CoolProp selon le backend."""
    return f"{backend}::{fluid}"


def _classify_phase_and_quality(
    h_J_kg: float, P_Pa: float, fluid: str
) -> tuple[float, str]:
    """Détermine la fraction vapeur dans [0, 1] et le libellé de phase."""
    h_liq = CP.PropsSI("H", "P", P_Pa, "Q", 0.0, fluid)
    h_vap = CP.PropsSI("H", "P", P_Pa, "Q", 1.0, fluid)
    tol = 1e-3  # J/kg

    if h_J_kg < h_liq - tol:
        return 0.0, "Liquide sous-refroidi"
    if abs(h_J_kg - h_liq) <= tol:
        return 0.0, "Liquide saturé"
    if h_J_kg > h_vap + tol:
        return 1.0, "Vapeur surchauffée"
    if abs(h_J_kg - h_vap) <= tol:
        return 1.0, "Vapeur saturée"

    x = (h_J_kg - h_liq) / (h_vap - h_liq)
    x_clamped = float(min(1.0, max(0.0, x)))
    return x_clamped, "Diphasique (L+V)"


def _validate_inputs(inputs: CycleInputs, nh3_fluid: str) -> None:
    """Valide la cohérence physique des paramètres avant les appels CoolProp."""
    if inputs.backend not in ("PR", "HEOS"):
        raise SimulationError(
            f"Backend thermodynamique inconnu : {inputs.backend!r} (attendu 'PR' ou 'HEOS')."
        )
    if inputs.m_nh3_kg_s <= 0:
        raise SimulationError("Le débit massique d'ammoniac doit être strictement positif.")
    if inputs.m_surf_kg_s <= 0:
        raise SimulationError("Le débit massique d'eau de surface doit être strictement positif.")
    if inputs.m_depth_kg_s <= 0:
        raise SimulationError("Le débit massique d'eau profonde doit être strictement positif.")
    if not (0.0 < inputs.eta_turbine <= 1.0):
        raise SimulationError("Le rendement isentropique de la turbine doit être compris dans ]0, 1].")
    if not (0.0 < inputs.eta_pompe <= 1.0):
        raise SimulationError("Le rendement de la pompe doit être compris dans ]0, 1].")
    if inputs.P2_Pa <= 0:
        raise SimulationError("La pression de sortie de la turbine (P2) doit être positive.")
    if inputs.pinch_min_K < 0:
        raise SimulationError("Le pincement minimal réglable doit être positif ou nul.")

    T1_K = inputs.T1_C + KELVIN_OFFSET
    Tmin = CP.PropsSI("Tmin", nh3_fluid)
    Tcrit = CP.PropsSI("Tcrit", nh3_fluid)
    if not (Tmin < T1_K < Tcrit - 0.5):
        raise SimulationError(
            f"La température T1 ({inputs.T1_C:.2f} °C) doit être comprise entre "
            f"{Tmin - KELVIN_OFFSET:.1f} °C et {Tcrit - KELVIN_OFFSET - 0.5:.1f} °C."
        )

    for label, T_C, P_Pa in (
        ("eau de surface", inputs.T_surf_in_C, inputs.P_surf_Pa),
        ("eau profonde", inputs.T_depth_in_C, inputs.P_depth_Pa),
    ):
        if P_Pa <= 0:
            raise SimulationError(f"La pression d'{label} doit être positive.")
        if not (0.0 <= T_C <= 99.0):
            raise SimulationError(
                f"La température d'{label} ({T_C:.2f} °C) doit être dans le domaine liquide [0, 99 °C]."
            )

    if inputs.T_surf_in_C <= inputs.T_depth_in_C:
        raise SimulationError(
            "La température d'eau de surface doit être strictement supérieure à celle de l'eau profonde."
        )


def compute_saturation_dome(
    backend: BackendType, T_min_C: float = -20.0, n_points: int = 80
) -> dict[str, list[float]]:
    """Calcule la cloche de saturation T-s de l'ammoniac pour le diagramme T-s."""
    fluid = _fluid_string(backend, "Ammonia")
    T_triple = CP.PropsSI("Ttriple", fluid) if backend == "HEOS" else CP.PropsSI("Tmin", fluid)
    T_crit = CP.PropsSI("Tcrit", fluid)
    s_crit = CP.PropsSI("S", "T", T_crit - 0.05, "Q", 0.5, fluid) / 1000.0

    T_start = max(T_min_C + KELVIN_OFFSET, T_triple + 2.0)
    T_end = T_crit - 0.2
    temperatures = np.linspace(T_start, T_end, n_points)

    T_liq_C: list[float] = []
    s_liq_kJ_kgK: list[float] = []
    T_vap_C: list[float] = []
    s_vap_kJ_kgK: list[float] = []

    for T_K in temperatures:
        try:
            s_l = CP.PropsSI("S", "T", float(T_K), "Q", 0.0, fluid) / 1000.0
            s_v = CP.PropsSI("S", "T", float(T_K), "Q", 1.0, fluid) / 1000.0
        except Exception:
            continue
        T_c = float(T_K) - KELVIN_OFFSET
        T_liq_C.append(T_c)
        s_liq_kJ_kgK.append(float(s_l))
        T_vap_C.append(T_c)
        s_vap_kJ_kgK.append(float(s_v))

    return {
        "T_C": T_liq_C + [float(T_crit) - KELVIN_OFFSET] + list(reversed(T_vap_C)),
        "s_kJ_kgK": s_liq_kJ_kgK + [float(s_crit)] + list(reversed(s_vap_kJ_kgK)),
        "T_liq_C": T_liq_C,
        "s_liq_kJ_kgK": s_liq_kJ_kgK,
        "T_vap_C": T_vap_C,
        "s_vap_kJ_kgK": s_vap_kJ_kgK,
    }


def simulate_cycle(inputs: CycleInputs) -> CycleResult:
    """Simule l'ensemble du cycle de Rankine OTEC à l'ammoniac et retourne les résultats."""
    nh3_fluid = _fluid_string(inputs.backend, "Ammonia")
    water_fluid = "HEOS::Water"

    _validate_inputs(inputs, nh3_fluid)

    # --- 1. Courant 1 : vapeur saturée à T1 ---
    T1_K = inputs.T1_C + KELVIN_OFFSET
    try:
        P1_Pa = float(CP.PropsSI("P", "T", T1_K, "Q", 1.0, nh3_fluid))
        h1_J = float(CP.PropsSI("H", "T", T1_K, "Q", 1.0, nh3_fluid))
        s1_J = float(CP.PropsSI("S", "T", T1_K, "Q", 1.0, nh3_fluid))
    except Exception as exc:
        raise SimulationError(f"Échec CoolProp au courant 1 : {exc}") from exc

    if inputs.P2_Pa >= P1_Pa:
        raise SimulationError(
            f"La pression de sortie turbine P2 ({inputs.P2_Pa / ATM_TO_PA:.4f} atm) doit être "
            f"strictement inférieure à la pression haute P1 ({P1_Pa / ATM_TO_PA:.4f} atm)."
        )

    P_triple_est = float(CP.PropsSI("P", "T", 200.0, "Q", 0.0, nh3_fluid))
    if inputs.P2_Pa < P_triple_est:
        raise SimulationError(
            f"La pression P2 ({inputs.P2_Pa:.0f} Pa) est trop basse (inférieure au domaine de saturation utilisable)."
        )

    s1 = StreamState(
        code="1",
        nom="Entrée turbine",
        fluide="NH3",
        T_K=T1_K,
        P_Pa=P1_Pa,
        m_kg_s=inputs.m_nh3_kg_s,
        h_kJ_kg=h1_J / 1000.0,
        s_kJ_kgK=s1_J / 1000.0,
        vapor_fraction=1.0,
        phase="Vapeur saturée",
    )

    # --- 2. Turbine X-1 -> Courant 2 ---
    P2_Pa = inputs.P2_Pa
    try:
        h2s_J = float(CP.PropsSI("H", "P", P2_Pa, "S", s1_J, nh3_fluid))
        T2s_K = float(CP.PropsSI("T", "P", P2_Pa, "S", s1_J, nh3_fluid))
        h2_J = h1_J - inputs.eta_turbine * (h1_J - h2s_J)
        T2_K = float(CP.PropsSI("T", "H", h2_J, "P", P2_Pa, nh3_fluid))
        s2_J = float(CP.PropsSI("S", "H", h2_J, "P", P2_Pa, nh3_fluid))
        x2, phase2 = _classify_phase_and_quality(h2_J, P2_Pa, nh3_fluid)
    except Exception as exc:
        raise SimulationError(f"Échec CoolProp dans la turbine X-1 : {exc}") from exc

    W_turb_kW = inputs.m_nh3_kg_s * (h1_J - h2_J) / 1000.0
    W_turb_iso_kW = inputs.m_nh3_kg_s * (h1_J - h2s_J) / 1000.0

    s2 = StreamState(
        code="2",
        nom="Sortie turbine",
        fluide="NH3",
        T_K=T2_K,
        P_Pa=P2_Pa,
        m_kg_s=inputs.m_nh3_kg_s,
        h_kJ_kg=h2_J / 1000.0,
        s_kJ_kgK=s2_J / 1000.0,
        vapor_fraction=x2,
        phase=phase2,
    )

    # --- 3. Condenseur HX-3 -> Courant 3 (liquide saturé à P2, Q = 0) ---
    try:
        T3_K = float(CP.PropsSI("T", "P", P2_Pa, "Q", 0.0, nh3_fluid))
        h3_J = float(CP.PropsSI("H", "P", P2_Pa, "Q", 0.0, nh3_fluid))
        s3_J = float(CP.PropsSI("S", "P", P2_Pa, "Q", 0.0, nh3_fluid))
    except Exception as exc:
        raise SimulationError(f"Échec CoolProp au condenseur HX-3 : {exc}") from exc

    Q_cond_kW = inputs.m_nh3_kg_s * (h2_J - h3_J) / 1000.0

    s3 = StreamState(
        code="3",
        nom="Sortie condenseur",
        fluide="NH3",
        T_K=T3_K,
        P_Pa=P2_Pa,
        m_kg_s=inputs.m_nh3_kg_s,
        h_kJ_kg=h3_J / 1000.0,
        s_kJ_kgK=s3_J / 1000.0,
        vapor_fraction=0.0,
        phase="Liquide saturé",
    )

    # --- 4. Pompe PUMP-1 -> Courant 4 ---
    try:
        h4s_J = float(CP.PropsSI("H", "P", P1_Pa, "S", s3_J, nh3_fluid))
        h4_J = h3_J + (h4s_J - h3_J) / inputs.eta_pompe
        T4_K = float(CP.PropsSI("T", "H", h4_J, "P", P1_Pa, nh3_fluid))
        s4_J = float(CP.PropsSI("S", "H", h4_J, "P", P1_Pa, nh3_fluid))
        x4, phase4 = _classify_phase_and_quality(h4_J, P1_Pa, nh3_fluid)
    except Exception as exc:
        raise SimulationError(f"Échec CoolProp dans la pompe PUMP-1 : {exc}") from exc

    W_pump_kW = inputs.m_nh3_kg_s * (h4_J - h3_J) / 1000.0
    W_pump_iso_kW = inputs.m_nh3_kg_s * (h4s_J - h3_J) / 1000.0

    s4 = StreamState(
        code="4",
        nom="Sortie pompe",
        fluide="NH3",
        T_K=T4_K,
        P_Pa=P1_Pa,
        m_kg_s=inputs.m_nh3_kg_s,
        h_kJ_kg=h4_J / 1000.0,
        s_kJ_kgK=s4_J / 1000.0,
        vapor_fraction=x4,
        phase=phase4,
    )

    # --- 5. Évaporateur HX-2 -> Courant 1A (vapeur saturée à P1) ---
    try:
        T1A_K = float(CP.PropsSI("T", "P", P1_Pa, "Q", 1.0, nh3_fluid))
        h1A_J = float(CP.PropsSI("H", "P", P1_Pa, "Q", 1.0, nh3_fluid))
        s1A_J = float(CP.PropsSI("S", "P", P1_Pa, "Q", 1.0, nh3_fluid))
        # Point de bulle côté évaporateur pour calcul exact du pincement interne
        h_bubble_J = float(CP.PropsSI("H", "P", P1_Pa, "Q", 0.0, nh3_fluid))
        T_bubble_K = float(CP.PropsSI("T", "P", P1_Pa, "Q", 0.0, nh3_fluid))
        s_bubble_J = float(CP.PropsSI("S", "P", P1_Pa, "Q", 0.0, nh3_fluid))
    except Exception as exc:
        raise SimulationError(f"Échec CoolProp à l'évaporateur HX-2 : {exc}") from exc

    Q_evap_kW = inputs.m_nh3_kg_s * (h1_J - h4_J) / 1000.0

    s1A = StreamState(
        code="1A",
        nom="Sortie évaporateur",
        fluide="NH3",
        T_K=T1A_K,
        P_Pa=P1_Pa,
        m_kg_s=inputs.m_nh3_kg_s,
        h_kJ_kg=h1A_J / 1000.0,
        s_kJ_kgK=s1A_J / 1000.0,
        vapor_fraction=1.0,
        phase="Vapeur saturée",
    )

    # --- 6. Eau de surface (HX-2) ---
    T_surf_in_K = inputs.T_surf_in_C + KELVIN_OFFSET
    cp_surf_J = float(CP.PropsSI("C", "T", T_surf_in_K, "P", inputs.P_surf_Pa, water_fluid))
    h_surf_in_J = float(CP.PropsSI("H", "T", T_surf_in_K, "P", inputs.P_surf_Pa, water_fluid))
    s_surf_in_J = float(CP.PropsSI("S", "T", T_surf_in_K, "P", inputs.P_surf_Pa, water_fluid))

    T_surf_out_K = T_surf_in_K - (Q_evap_kW * 1000.0) / (inputs.m_surf_kg_s * cp_surf_J)
    h_surf_out_J = h_surf_in_J - (Q_evap_kW * 1000.0) / inputs.m_surf_kg_s
    s_surf_out_J = s_surf_in_J + cp_surf_J * float(np.log(max(T_surf_out_K, 1.0) / T_surf_in_K))

    s_surf_in = StreamState(
        code="SW-IN",
        nom="Eau de surface entrée",
        fluide="H2O",
        T_K=T_surf_in_K,
        P_Pa=inputs.P_surf_Pa,
        m_kg_s=inputs.m_surf_kg_s,
        h_kJ_kg=h_surf_in_J / 1000.0,
        s_kJ_kgK=s_surf_in_J / 1000.0,
        vapor_fraction=0.0,
        phase="Liquide",
    )
    s_surf_out = StreamState(
        code="SW-OUT",
        nom="Eau de surface sortie",
        fluide="H2O",
        T_K=T_surf_out_K,
        P_Pa=inputs.P_surf_Pa,
        m_kg_s=inputs.m_surf_kg_s,
        h_kJ_kg=h_surf_out_J / 1000.0,
        s_kJ_kgK=s_surf_out_J / 1000.0,
        vapor_fraction=0.0,
        phase="Liquide",
    )

    # --- 7. Eau profonde (HX-3) ---
    T_depth_in_K = inputs.T_depth_in_C + KELVIN_OFFSET
    cp_depth_J = float(CP.PropsSI("C", "T", T_depth_in_K, "P", inputs.P_depth_Pa, water_fluid))
    h_depth_in_J = float(CP.PropsSI("H", "T", T_depth_in_K, "P", inputs.P_depth_Pa, water_fluid))
    s_depth_in_J = float(CP.PropsSI("S", "T", T_depth_in_K, "P", inputs.P_depth_Pa, water_fluid))

    if inputs.reproduce_dwsim_depth:
        T_depth_out_K = DWSIM_REFERENCE["T_depth_out_K"]
        depth_fluid_label = "50% NH3 / 50% H2O (réf. DWSIM)"
    else:
        T_depth_out_K = T_depth_in_K + (Q_cond_kW * 1000.0) / (inputs.m_depth_kg_s * cp_depth_J)
        depth_fluid_label = "H2O"

    h_depth_out_J = h_depth_in_J + (Q_cond_kW * 1000.0) / inputs.m_depth_kg_s
    s_depth_out_J = s_depth_in_J + cp_depth_J * float(np.log(max(T_depth_out_K, 1.0) / T_depth_in_K))

    s_depth_in = StreamState(
        code="DW-IN",
        nom="Eau profonde entrée",
        fluide=depth_fluid_label,
        T_K=T_depth_in_K,
        P_Pa=inputs.P_depth_Pa,
        m_kg_s=inputs.m_depth_kg_s,
        h_kJ_kg=h_depth_in_J / 1000.0,
        s_kJ_kgK=s_depth_in_J / 1000.0,
        vapor_fraction=0.0,
        phase="Liquide",
    )
    s_depth_out = StreamState(
        code="DW-OUT",
        nom="Eau profonde sortie",
        fluide=depth_fluid_label,
        T_K=T_depth_out_K,
        P_Pa=inputs.P_depth_Pa,
        m_kg_s=inputs.m_depth_kg_s,
        h_kJ_kg=h_depth_out_J / 1000.0,
        s_kJ_kgK=s_depth_out_J / 1000.0,
        vapor_fraction=0.0,
        phase="Liquide",
    )

    # --- 8. Bilans globaux et rendements ---
    W_net_kW = W_turb_kW - W_pump_kW
    eta_therm = W_net_kW / Q_evap_kW if Q_evap_kW > 0 else 0.0
    eta_carnot = 1.0 - (T_depth_in_K / T_surf_in_K)
    carnot_ratio = eta_therm / eta_carnot if eta_carnot > 0 else 0.0
    residual_kW = Q_evap_kW - Q_cond_kW - W_net_kW

    # --- 9. Pincements et débit minimal d'eau profonde (eau pure) ---
    # Évaporateur HX-2 (contre-courant) :
    # Extrémité chaude (T_surf_in - T1A), point de bulle NH3 (T_surf_bubble - T_bubble), extrémité froide (T_surf_out - T4)
    Q_lat_evap_W = inputs.m_nh3_kg_s * (h1A_J - h_bubble_J)
    T_surf_at_bubble_K = T_surf_in_K - Q_lat_evap_W / (inputs.m_surf_kg_s * cp_surf_J)
    pinch_evap_K = min(
        T_surf_in_K - T1A_K,
        T_surf_at_bubble_K - T_bubble_K,
        T_surf_out_K - T4_K,
    )

    # Condenseur HX-3 (contre-courant) :
    # L'ammoniac condense à T3_K (si surchauffé en 2, point de rosée également à T3_K)
    pinch_cond_K = min(T2_K - T_depth_out_K, T3_K - T_depth_out_K, T3_K - T_depth_in_K)

    # Débit minimal d'eau profonde PURE pour respecter pinch_min_K
    T_depth_out_max_K = T3_K - inputs.pinch_min_K
    if T_depth_out_max_K > T_depth_in_K:
        m_depth_min_kg_s: float | None = (Q_cond_kW * 1000.0) / (
            cp_depth_J * (T_depth_out_max_K - T_depth_in_K)
        )
    else:
        m_depth_min_kg_s = None

    # --- Diagnostics physiques (Second principe, diphasique, débit eau) ---
    diagnostics: list[DiagnosticMessage] = []

    if not (0.0 < x2 < 1.0):
        diagnostics.append(
            DiagnosticMessage(
                niveau="error",
                equipement="Turbine X-1",
                message=(
                    f"Le courant 2 n'est pas diphasique (fraction vapeur x2 = {x2:.4f}, "
                    f"phase : {phase2}). Ajustez P2 ou T1."
                ),
            )
        )

    if T_surf_out_K <= 273.15:
        diagnostics.append(
            DiagnosticMessage(
                niveau="error",
                equipement="Évaporateur HX-2",
                message=(
                    f"L'eau de surface gèlerait en sortie ({T_surf_out_K - KELVIN_OFFSET:.2f} °C) : "
                    "augmentez le débit d'eau de surface."
                ),
            )
        )

    if pinch_evap_K <= 0.0:
        diagnostics.append(
            DiagnosticMessage(
                niveau="error",
                equipement="Évaporateur HX-2",
                message=(
                    f"Violation du second principe dans HX-2 : pincement négatif ou nul "
                    f"({pinch_evap_K:.2f} K). L'eau de surface est trop froide ou son débit est insuffisant."
                ),
            )
        )
    elif pinch_evap_K < inputs.pinch_min_K:
        diagnostics.append(
            DiagnosticMessage(
                niveau="warning",
                equipement="Évaporateur HX-2",
                message=(
                    f"Pincement faible dans HX-2 ({pinch_evap_K:.2f} K < {inputs.pinch_min_K:.2f} K)."
                ),
            )
        )

    if inputs.reproduce_dwsim_depth:
        min_txt = f"{m_depth_min_kg_s:.2f} kg/s" if m_depth_min_kg_s is not None else "impossible"
        diagnostics.append(
            DiagnosticMessage(
                niveau="info",
                equipement="Condenseur HX-3",
                message=(
                    "Mode DWSIM activé : la température de sortie d'eau profonde affichée (7,043 °C) "
                    "correspond au fichier DWSIM contenant par erreur un mélange 50 % NH3 / 50 % H2O. "
                    f"Avec de l'eau pure et un pincement de {inputs.pinch_min_K:.1f} K, le débit minimal requis "
                    f"serait de {min_txt}."
                ),
            )
        )
    else:
        if m_depth_min_kg_s is None:
            diagnostics.append(
                DiagnosticMessage(
                    niveau="error",
                    equipement="Condenseur HX-3",
                    message=(
                        f"Impossible de condenser l'ammoniac à {T3_K - KELVIN_OFFSET:.2f} °C avec une eau profonde à "
                        f"{inputs.T_depth_in_C:.2f} °C et un pincement de {inputs.pinch_min_K:.2f} K."
                    ),
                )
            )
        elif pinch_cond_K <= 0.0:
            diagnostics.append(
                DiagnosticMessage(
                    niveau="error",
                    equipement="Condenseur HX-3",
                    message=(
                        f"Débit d'eau profonde insuffisant ({inputs.m_depth_kg_s:.2f} kg/s < {m_depth_min_kg_s:.2f} kg/s) : "
                        f"la température de sortie de l'eau ({T_depth_out_K - KELVIN_OFFSET:.2f} °C) dépasse "
                        f"celle de l'ammoniac ({T3_K - KELVIN_OFFSET:.2f} °C), ce qui viole le second principe "
                        f"(pincement = {pinch_cond_K:.2f} K)."
                    ),
                )
            )
        elif inputs.m_depth_kg_s < m_depth_min_kg_s:
            diagnostics.append(
                DiagnosticMessage(
                    niveau="warning",
                    equipement="Condenseur HX-3",
                    message=(
                        f"Débit d'eau profonde ({inputs.m_depth_kg_s:.2f} kg/s) inférieur au minimum requis "
                        f"({m_depth_min_kg_s:.2f} kg/s) pour un pincement de {inputs.pinch_min_K:.2f} K "
                        f"(pincement actuel : {pinch_cond_K:.2f} K)."
                    ),
                )
            )

    if W_net_kW <= 0.0:
        diagnostics.append(
            DiagnosticMessage(
                niveau="error",
                equipement="Bilan global",
                message=f"La puissance nette du cycle est négative ou nulle ({W_net_kW:.3f} kW).",
            )
        )

    equipment = EquipmentResults(
        W_turb_kW=W_turb_kW,
        W_turb_isentropic_kW=W_turb_iso_kW,
        W_pump_kW=W_pump_kW,
        W_pump_isentropic_kW=W_pump_iso_kW,
        W_net_kW=W_net_kW,
        Q_cond_kW=Q_cond_kW,
        Q_evap_kW=Q_evap_kW,
        eta_therm=eta_therm,
        eta_carnot=eta_carnot,
        carnot_ratio=carnot_ratio,
        energy_balance_residual_kW=residual_kW,
        pinch_cond_K=pinch_cond_K,
        pinch_evap_K=pinch_evap_K,
        m_depth_min_kg_s=m_depth_min_kg_s,
        cp_surf_kJ_kgK=cp_surf_J / 1000.0,
        cp_depth_kJ_kgK=cp_depth_J / 1000.0,
        recycle_dT_K=abs(T1A_K - T1_K),
        recycle_dP_Pa=0.0,
        recycle_dh_kJ_kg=abs(h1A_J - h1_J) / 1000.0,
        recycle_ds_kJ_kgK=abs(s1A_J - s1_J) / 1000.0,
        T_bubble_P1_C=T_bubble_K - KELVIN_OFFSET,
        s_bubble_P1_kJ_kgK=s_bubble_J / 1000.0,
        T2s_C=T2s_K - KELVIN_OFFSET,
    )

    streams = {
        "1": s1,
        "2": s2,
        "3": s3,
        "4": s4,
        "1A": s1A,
        "SW-IN": s_surf_in,
        "SW-OUT": s_surf_out,
        "DW-IN": s_depth_in,
        "DW-OUT": s_depth_out,
    }

    dome = compute_saturation_dome(inputs.backend)

    return CycleResult(
        inputs=inputs,
        streams=streams,
        equipment=equipment,
        diagnostics=diagnostics,
        saturation_dome=dome,
    )


@dataclass(frozen=True)
class ComparisonRow:
    """Ligne de comparaison entre la simulation Python et la référence DWSIM."""

    grandeur: str
    unite: str
    dwsim: float
    python: float
    ecart_pct: float
    ecart_abs: float
    remarque: str = ""


def build_dwsim_comparison(result: CycleResult) -> list[ComparisonRow]:
    """Construit le tableau de comparaison entre le résultat Python et DWSIM."""
    s = result.streams
    eq = result.equipment

    depth_note = (
        "Réf. DWSIM reprise (mélange 50/50 NH3-H2O)"
        if result.inputs.reproduce_dwsim_depth
        else "Eau pure (dans DWSIM : erreur 50/50 NH3-H2O)"
    )

    items: list[tuple[str, str, float, float, str]] = [
        ("Pression courant 1 (P1)", "Pa", DWSIM_REFERENCE["P1_Pa"], s["1"].P_Pa, ""),
        ("Température sortie turbine (T2)", "K", DWSIM_REFERENCE["T2_K"], s["2"].T_K, ""),
        ("Fraction vapeur sortie turbine (x2)", "-", DWSIM_REFERENCE["x2"], s["2"].vapor_fraction, ""),
        ("Température sortie condenseur (T3)", "K", DWSIM_REFERENCE["T3_K"], s["3"].T_K, ""),
        ("Température sortie pompe (T4)", "K", DWSIM_REFERENCE["T4_K"], s["4"].T_K, ""),
        ("Température sortie évaporateur (T1A)", "K", DWSIM_REFERENCE["T1A_K"], s["1A"].T_K, ""),
        ("Puissance turbine (E1)", "kW", DWSIM_REFERENCE["W_turb_kW"], eq.W_turb_kW, ""),
        (
            "Puissance pompe (E4)",
            "kW",
            DWSIM_REFERENCE["W_pump_kW"],
            eq.W_pump_kW,
            "Écart attendu 10-12 % (densité liquide)",
        ),
        ("Chaleur évaporateur (HX-2)", "kW", DWSIM_REFERENCE["Q_evap_kW"], eq.Q_evap_kW, ""),
        ("Chaleur condenseur (HX-3)", "kW", DWSIM_REFERENCE["Q_cond_kW"], eq.Q_cond_kW, ""),
        ("Température eau de surface sortie", "K", DWSIM_REFERENCE["T_surf_out_K"], s["SW-OUT"].T_K, ""),
        ("Température eau profonde sortie", "K", DWSIM_REFERENCE["T_depth_out_K"], s["DW-OUT"].T_K, depth_note),
    ]

    rows: list[ComparisonRow] = []
    for grandeur, unite, ref_val, py_val, remarque in items:
        ecart_abs = py_val - ref_val
        ecart_pct = abs(ecart_abs) / abs(ref_val) * 100.0 if ref_val != 0 else 0.0
        rows.append(
            ComparisonRow(
                grandeur=grandeur,
                unite=unite,
                dwsim=ref_val,
                python=py_val,
                ecart_pct=ecart_pct,
                ecart_abs=ecart_abs,
                remarque=remarque,
            )
        )
    return rows

