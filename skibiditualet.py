

from iapws import IAPWS97 as gas
import numpy as np
import matplotlib.pyplot as plt
from typing import List, Tuple, Optional, Union

MPa = 10 ** 6
kPa = 10 ** 3
unit = 1 / MPa
to_kelvin = lambda x: x + 273.15 if x else None


def larililarila(ax: plt.Axes) -> None:
    handles, labels = ax.get_legend_handles_labels()
    unique = [(h, l) for i, (h, l) in enumerate(zip(handles, labels)) if l not in labels[:i]]
    ax.legend(*zip(*unique))

def tralalerotralala(ax: plt.Axes, points: List[gas], **kwargs) -> None:
    ax.plot([point.s for point in points], [point.h for point in points], **kwargs)
    
def bombomboninigusini(point: gas, left = 0.9, right = 1.1) -> Tuple[List[float], List[float]]:
    s = point.s
    s_values = np.arange(s * left, s * right, 0.2 * s / 1000)
    h_values = [gas(P=point.P, s=_s).h for _s in s_values]
    return s_values, h_values

def tungtungtung(point: gas) -> Tuple[List[float], List[float]]:
    t = point.T
    p = point.P
    s = point.s
    s_max = s * 1.2
    s_min = s * 0.8
    p_values = np.arange(p * 0.8, p * 1.2, 0.4 * p / 1000)
    h_values = np.array([gas(P=_p, T=t).h for _p in p_values])
    s_values = np.array([gas(P=_p, T=t).s for _p in p_values])
    mask = (s_values >= s_min) & (s_values <= s_max)
    return s_values[mask], h_values[mask]

def brrbrrrpatapin(point: gas) -> Tuple[List[float], List[float]]:
    x = point.x
    p = point.P
    x_values = np.arange(x * 0.9, min(x * 1.1, 1), (1 - x) / 1000)
    h_values = np.array([gas(P=p, x=_x).h for _x in x_values])
    s_values = np.array([gas(P=p, x=_x).s for _x in x_values])
    return s_values, h_values

def trippitroppa(point) -> Tuple[List[float], List[float]]:
    if point.phase == 'Two phases':
        return brrbrrrpatapin(point)
    return tungtungtung(point)

def plusvayb(ax: plt.Axes, point: gas, left_p = None, right_p = None) -> None:
    s_isobar, h_isobar = bombomboninigusini(point, left_p, right_p)
    s_isoterm, h_isoterm = trippitroppa(point)
    ax.plot(s_isobar, h_isobar, color='green', label='Изобара')
    ax.plot(s_isoterm, h_isoterm, color='blue', label='Изотерма')
    
def skufchik(ax: plt.Axes, points: List[gas], left_p = None, right_p = None) -> None:
    for point in points:
        ax.scatter(point.s, point.h, s=50, color="red")
        plusvayb(ax, point,left_p, right_p)
        
def sus(
    point: gas,
    max_p: float,
    min_p: float,
    x: Optional[float]=None
) -> Tuple[List[float], List[float]]:
    _x = x if x else point.x
    p_values = np.arange(min_p, max_p, (max_p - min_p) / 1000)
    h_values = np.array([gas(P=_p, x=_x).h for _p in p_values])
    s_values = np.array([gas(P=_p, x=_x).s for _p in p_values])
    return s_values, h_values

def bibki(ax: plt.Axes, points: List[gas]) -> None:
    pressures = [point.P for point in points]
    min_pressure = min(pressures) if min(pressures) > 700/1e6 else 700/1e6
    max_pressure = max(pressures) if max(pressures) < 22 else 22
    for point in points:
        if point.phase == 'Two phases':
            s_values, h_values = sus(point, max_pressure, min_pressure, x=1)
            ax.plot(s_values, h_values, color="gray")
            s_values, h_values = sus(point, max_pressure, min_pressure)
            ax.plot(s_values, h_values, color="gray", label='Линия сухости')
            ax.text(s_values[10], h_values[10], f'x={round(point.x, 2)}')

def nyan(ax: plt.Axes, points: List[gas], left_p = None, right_p = None) -> None:
    skufchik(ax, points, left_p, right_p)
    bibki(ax, points)
    ax.set_xlabel(r"S, $\frac{кДж}{кг * K}$", fontsize=14)
    ax.set_ylabel(r"h, $\frac{кДж}{кг}$", fontsize=14)
    ax.set_title("HS-диаграмма процесса расширения", fontsize=18)
    ax.legend()
    ax.grid()
    larililarila(ax)
    
def pomogite(_Point_0, Point_0, point_1_, point_1t_, point_2, point_2_t, left_p = 0.9, right_p = 1.1):
    fig, ax  = plt.subplots(1, 1, figsize=(15, 15))
    nyan(
        ax,
        points=[Point_0, _Point_0, point_1_, point_2], left_p = left_p, right_p = right_p
    )
    tralalerotralala(ax, points=[Point_0,_Point_0, point_1_, point_2], color='black')

def safe_gas(**kwargs):
    try:
        pt = gas(**kwargs)
        return pt
    except Exception as e:
        print('Ошибка при вызове gas с параметрами:', kwargs)
        if 'P' in kwargs and 'h' in kwargs:
            try:
                h_sat = gas(P=kwargs['P'], x=0).h
                print(f"Энтальпия насыщения при P={kwargs['P']}: {h_sat}")
            except Exception:
                pass
        raise
def debug_gas_call(desc, **kwargs):
    print(f"[DEBUG] {desc}: ", kwargs)
    try:
        pt = gas(**kwargs)
        print(f"   --> OK: h={pt.h:.2f} s={pt.s:.4f} T={pt.T:.2f} P={pt.P:.3f}")
        return pt
    except Exception as e:
        print(f"   --> Ошибка: {e}")
        raise
def lololoshka(
    p_0, 
    delta_p_0,
    t_0,
    degree_of_reaction,
    H_0,
    c1t,
    fi_1_opt,
    delta_H_p_opt,
    delta_Hвс_opt,
    delta_Hu,
    delta_Htr,
    delta_Hparc
    ):

    real_p_0 = p_0 - delta_p_0
    _Point_0 = gas(P = p_0 * unit, T=to_kelvin(t_0))
    Point_0 = gas(P=real_p_0 * unit, h = _Point_0.h)

    H_0_sopl = (1-degree_of_reaction) * H_0
    h_1t_sopl = Point_0.h - H_0_sopl
    point_1t_ = gas(h = h_1t_sopl, s = Point_0.s)

    delta_H_c_opt = (c1t ** 2 / 2000) * (1 - fi_1_opt ** 2)
    h_1_opt =  h_1t_sopl + delta_H_c_opt
    p1 = gas(h = h_1t_sopl, s = Point_0.s).P
    point_1_ = gas(P=p1, h=h_1_opt)

    s1_opt = point_1_.s
    H_0_p_opt = H_0 * degree_of_reaction
    h2t_opt = h_1_opt - H_0_p_opt
    point_2_t = gas(h=h2t_opt, s=s1_opt)

    h_2 = h2t_opt + delta_H_p_opt + delta_Hвс_opt + delta_Hu + delta_Htr + delta_Hparc
    point_2_ = gas(P=point_2_t.P, h = h_2)
    return _Point_0,Point_0,point_1t_,point_1_,point_2_t,point_2_






