from shkololo import shkololo
import numpy as np
import matplotlib.pyplot as plt
from typing import List, Tuple, Optional, Union
from iapws import IAPWS97 as gas
import pandas as pd
from scipy.optimize import fsolve
from scipy import interpolate
from iapws import IAPWS97

MPa = 10 ** 6
kPa = 10 ** 3
unit = 1 / MPa
to_kelvin = lambda x: x + 273.15 if x else None

from iapws import IAPWS97

# 1. Начальная точка
point_0 = IAPWS97(P=p_0 / MPa, T=t_0 + 273.15)
h_0 = point_0.h
s_0 = point_0.s

# 2. Разбивка по энтальпии
H0_stages = np.full(Z, H0_total / Z)
h_stages = [h_0]
for i in range(Z):
    h_next = h_stages[-1] - H0_stages[i]
    h_stages.append(h_next)

# 3. Массив точек на ступенях (P, T берём из iapws97 по (h, s))
points = []
for h in h_stages:
    pt = IAPWS97(h=h, s=s_0)  # изоэнтропно, как идеальный процесс
    points.append(pt)

# 4. Для 6-й ступени:
i = 5  # 6-я ступень
p_0_6 = points[i].P * MPa
t_0_6 = points[i].T - 273.15

# теперь magnus и остальные функции с этими значениями!


def wisp(
    p_0,
    t_0,
    delta_p_0,
    p_overheating,
    t_overheating,
    delta_p_overheating,
    delta_p_1,
    p_k,
    p_feed_water,
    t_feed_water,
    internal_efficiency
    ):
    
    real_p_0 = p_0 - delta_p_0
    real_p1t = p_overheating + delta_p_overheating
    real_p_overheating = p_overheating - delta_p_1
    _point_0 = shkololo(p = p_0 * unit, T=to_kelvin(t_0))
    point_0 = shkololo(p=real_p_0 * unit, h=_point_0.h)
    point_1t = shkololo(p=real_p1t * unit, s=_point_0.s)
    hp_heat_drop = (_point_0.h - point_1t.h) * internal_efficiency
    h_1 = point_0.h - hp_heat_drop
    point_1 = shkololo(p=real_p1t * unit, h=h_1)
    _point_overheating = shkololo(p=p_overheating * unit, T=to_kelvin(t_overheating))
    point_overheating = shkololo(p=real_p_overheating * unit, h=_point_overheating.h)
    point_2t = shkololo(p=p_k * unit, s=_point_overheating.s)
    lp_heat_drop = (_point_overheating.h - point_2t.h) * internal_efficiency
    h_2 = point_overheating.h - lp_heat_drop
    point_2 = shkololo(p = p_k * unit, h = h_2)
    point_k_water = shkololo(p=p_k * unit, x=0)
    point_feed_water = shkololo(p=p_feed_water * unit, T=to_kelvin(t_feed_water))
    return (
        _point_0,
        point_0, 
        point_1t, 
        hp_heat_drop, 
        point_1, 
        _point_overheating, 
        point_overheating,
        point_2t,
        lp_heat_drop, 
        point_2, 
        point_k_water, 
        point_feed_water
    )


def viper(
    point_0,
    point_1t,
    point_2,
    _point_overheating,
    point_overheating,
    point_k_water,
    point_feed_water
    ):
    numenator_without = point_2.T * (_point_overheating.s - point_k_water.s)
    denumenator_without = (point_0.h - point_1t.h) + (point_overheating.h - point_k_water.h)
    without_part = 1 - (numenator_without / denumenator_without)


    numenator_infinity = point_2.T * (_point_overheating.s - point_feed_water.s)
    denumenator_infinity = (point_0.h - point_1t.h) + (point_overheating.h - point_feed_water.h)
    infinity_part = 1 - (numenator_infinity / denumenator_infinity)

    ksi_infinity = 1 - (without_part / infinity_part)
    return ksi_infinity 

def axe(
    point_0,
    point_1t,
    point_2,
    _point_overheating,
    hp_heat_drop,
    lp_heat_drop,
    point_overheating,
    point_k_water,
    point_feed_water,
    otn_ksi,
    ):
    numenator_without = point_2.T * (_point_overheating.s - point_k_water.s)
    denumenator_without = (point_0.h - point_1t.h) + (point_overheating.h - point_k_water.h)
    without_part = 1 - (numenator_without / denumenator_without)
    numenator_infinity = point_2.T * (_point_overheating.s - point_feed_water.s)
    denumenator_infinity = (point_0.h - point_1t.h) + (point_overheating.h - point_feed_water.h)
    infinity_part = 1 - (numenator_infinity / denumenator_infinity)
    ksi_infinity = 1 - (without_part / infinity_part)
    ksi = otn_ksi*ksi_infinity
    eff_num = hp_heat_drop + lp_heat_drop
    eff_denum = hp_heat_drop + (point_overheating.h - point_k_water.h)
    efficiency = (eff_num / eff_denum) * (1 / (1 - ksi))
    return efficiency


def MK(
    point_0,
    point_1t,
    point_2,
    _point_overheating,
    hp_heat_drop,
    lp_heat_drop,
    point_overheating,
    point_k_water,
    point_feed_water,
    otn_ksi,
    electrical_power,
    point_1,
    mechanical_efficiency,
    generator_efficiency
    ):
    numenator_without = point_2.T * (_point_overheating.s - point_k_water.s)
    denumenator_without = (point_0.h - point_1t.h) + (point_overheating.h - point_k_water.h)
    without_part = 1 - (numenator_without / denumenator_without)


    numenator_infinity = point_2.T * (_point_overheating.s - point_feed_water.s)
    denumenator_infinity = (point_0.h - point_1t.h) + (point_overheating.h - point_feed_water.h)
    infinity_part = 1 - (numenator_infinity / denumenator_infinity)

    ksi_infinity = 1 - (without_part / infinity_part)
    ksi = otn_ksi*ksi_infinity
    eff_num = hp_heat_drop + lp_heat_drop
    eff_denum = hp_heat_drop + (point_overheating.h - point_k_water.h)
    efficiency = (eff_num / eff_denum) * (1 / (1 - ksi))

    estimated_heat_drop = efficiency * ((point_0.h - point_feed_water.h) + (point_overheating.h - point_1.h))
    huskar = electrical_power / (estimated_heat_drop * 1000 * mechanical_efficiency * generator_efficiency)
    

    mass_flow_denum = (point_2.h - point_k_water.h) * 1000 * mechanical_efficiency * generator_efficiency
    mass_flow_factor = (1/efficiency) - 1
    bruda = electrical_power /(mass_flow_denum * mass_flow_factor)

    return huskar,bruda

def huskar(electrical_power, point_0, point_feed_water, p_overheating, point_1, eff, mechanical_efficiency, generator_efficiency):
    estimated_heat_drop = eff * ((point_0.h - point_feed_water.h) + (p_overheating.h - point_1.h))
    huskar = electrical_power / (estimated_heat_drop * 1000 * mechanical_efficiency * generator_efficiency)
    return huskar


def bruda(point_2, point_k_water, electrical_power, eff, mechanical_efficiency, generator_efficiency):
    mass_flow_denum = (point_2.h - point_k_water.h) * 1000 * mechanical_efficiency * generator_efficiency
    mass_flow_factor = (1/eff) - 1
    bruda = electrical_power /(mass_flow_denum * mass_flow_factor)
    return bruda




def shamanchik(ax: plt.Axes) -> None:
     handles, labels = ax.get_legend_handles_labels()
     unique = [(h, l) for i, (h, l) in enumerate(zip(handles, labels)) if l not in labels[:i]]
     ax.legend(*zip(*unique))

def cklokwerk(ax: plt.Axes, points: List[shkololo], **kwargs) -> None:
    ax.plot([point.s for point in points], [point.h for point in points], **kwargs)

def chen(point: shkololo) -> Tuple[List[float], List[float]]:
    s = point.s
    s_values = np.arange(s * 0.9, s * 1.1, 0.2 * s / 1000)
    h_values = [shkololo(p=point.p , s=_s).h for _s in s_values]
    return s_values, h_values

def wilka(point:shkololo) -> Tuple[List[float], List[float]]:
    T = point.T
    p = point.p
    s = point.s
    s_max = s * 1.2
    s_min = s * 0.8
    p_values = np.arange(p * 0.8, p * 1.2, (0.4 * p) / 1000)
    h_values = np.array([(shkololo(p=p_ , T=T)).h for p_ in p_values])
    s_values = np.array([(shkololo(p=p_, T=T)).s for p_ in p_values])
    mask = (s_values >= s_min) & (s_values <= s_max)
    return s_values[mask], h_values[mask]

def drowka(point: shkololo) -> Tuple[List[float], List[float]]:
    x = point.x
    p = point.p    
    x_values = np.arange(x * 0.9, min(x * 1.1, 1), (1 - x) / 1000)
    h_values = np.array([shkololo(p=p, x=_x).h for _x in x_values])
    s_values = np.array([shkololo(p=p, x=_x).s for _x in x_values])
    return s_values, h_values

def enigma(point) -> Tuple[List[float], List[float]]:
     if point.phase == 'Two phases':
            return drowka(point)

     return wilka(point)

def gyrocoper(ax: plt.Axes, point: shkololo) -> None:
    s_isobar, h_isobar = chen(point)
    s_isoterm, h_isoterm = enigma(point)
    ax.plot(s_isobar, h_isobar, color='green', label='Изобара')
    ax.plot(s_isoterm, h_isoterm, color='blue', label='Изотерма')

def invoker(ax: plt.Axes, points: List[shkololo]) -> None:
        for point in points:
            ax.scatter(point.s, point.h, s=50, color="red")
            gyrocoper(ax, point)

def juggernaut(
        point: shkololo,
        max_p: float,
        min_p: float,
        x: Optional[float]=None
    ) -> Tuple[List[float], List[float]]:
        _x = x if x else point.x
        p_values = np.arange(min_p, max_p, (max_p - min_p) / 1000)
        h_values = np.array([shkololo(p=_p, x=_x).h for _p in p_values])
        s_values = np.array([shkololo(p=_p, x=_x).s for _p in p_values])
        return s_values, h_values

def kunkka(ax: plt.Axes, points: List[shkololo]) -> None:
    pressures = [point.p for point in points]
    min_pressure = min(pressures) if min(pressures) > 700/1e6 else 700/1e6
    max_pressure = max(pressures) if max(pressures) < 22 else 22
    for point in points:
        if point.phase == 'Two phases':
            s_values, h_values = juggernaut(point, max_pressure, min_pressure, x=1)
            ax.plot(s_values, h_values, color="gray")
            s_values, h_values = juggernaut(point, max_pressure, min_pressure)
            ax.plot(s_values, h_values, color="gray", label='Линия сухости')
            ax.text(s_values[10], h_values[10], f'x={round(point.x, 2)}')

def lich(ax: plt.Axes, points: List[shkololo]) -> None:
    invoker(ax, points)
    kunkka(ax, points)
    ax.set_xlabel(r"S, $\frac{кДж}{кг * K}$", fontsize=14)
    ax.set_ylabel(r"h, $\frac{кДж}{кг}$", fontsize=14)
    ax.set_title("HS-диаграмма процесса расширения", fontsize=18)
    ax.legend()
    ax.grid()
    shamanchik(ax)

def lifestealer( _point_0, point_0, point_1t, point_1, _point_overheating, point_overheating, point_2, point_2t):
    fig, ax  = plt.subplots(1, 1, figsize=(15, 15))
    lich(
        ax,
        points=[_point_0, point_0, point_1t, point_1, _point_overheating, point_overheating, point_2, point_2t]
    )
    cklokwerk(ax, points=[_point_0, point_0, point_1], color='black')
    cklokwerk(ax, points=[_point_overheating, point_overheating, point_2], color='black')
    cklokwerk(ax, points=[_point_0, point_0, point_1t], alpha=0.5, color='magenta')
    cklokwerk(ax, points=[_point_overheating, point_overheating, point_2t], alpha=0.5, color='magenta')


def leon(D_average, F1, alfa_1э, b1, c1t,in_mass_flow, v1t): 
    n=50
    u = np.pi * D_average * n
    el1 = F1/(np.pi * D_average * np.sin(np.radians(alfa_1э)))
    e_opt = 5*(el1)**0.5
    l1 = el1/e_opt
    mu11 = 0.982 - 0.005*(b1/1000*l1)
    F1 = (in_mass_flow * v1t) / (mu11 * c1t)
    el1 = F1/(np.pi * D_average * np.sin(np.radians(alfa_1э)))
    e_opt = 5*(el1)**0.5
    l1 = el1/e_opt
    mu11 = 0.982 - 0.005*(b1/1000*l1)
    F1 = (in_mass_flow * v1t) / (mu11 * c1t)
    fi_1 = 0.98 - 0.008*(b1/1000*l1)
    c1 = c1t*fi_1
    alfa1 = np.degrees(np.arcsin((mu11/fi_1)* np.sin(np.radians(alfa_1э))))
    w_1 = np.sqrt(c1 ** 2 + u ** 2 - 2 * c1 * u * np.cos(np.radians(alfa1)))
    beta_1 = np.degrees(np.arccos(((np.cos(np.radians(alfa1)))*c1 - u )/ w_1))
    return el1, e_opt, l1, mu11, fi_1, c1, alfa1, w_1, beta_1


def magnus(H_0, degree_of_reaction, G,p_0, t_0,delta_p_0):
    real_p_0 = p_0 - delta_p_0
    point_0 = gas(P=real_p_0*unit, T=to_kelvin(t_0))
    H_0_sopl = (1-degree_of_reaction) * H_0
    h_1t_sopl = point_0.h - H_0_sopl
    point_11 = gas(h = h_1t_sopl, s = point_0.s)
    p1 = gas(h = h_1t_sopl, s = point_0.s).P
    v1t = point_11.v
    c1t = (2000 * H_0_sopl) ** 0.5
    a1t = point_11.w
    M1t=c1t/a1t
    mu1 = 0.97
    F1 = (G * v1t) / (mu1 * c1t)
    return H_0_sopl, h_1t_sopl, p1, v1t, a1t, c1t, M1t, F1



def mars(H_0, degree_of_reaction, c1t, fi_1, h_1t_sopl, p1, w_1,l1):
    H_0_p = H_0 * degree_of_reaction
    delta_H_c = (c1t ** 2 / 2000) * (1 - fi_1 ** 2)
    h_1 =  h_1t_sopl + delta_H_c
    point_22 = [gas(P=p1, h=h) for h in h_1]
    s1 = np.array([point.s for point in point_22])
    h2t = h_1 - H_0_p
    point_33 = [gas(h=h, s=s) for h,s in zip(h2t, s1)]
    p2 = np.array([point.P for point in point_33])
    v2t = np.array([point.v for point in point_33])
    w2t = np.sqrt(2 * H_0_p * 1000 + w_1 ** 2)
    delta = 0.0035
    l2 = l1 + delta
    k2 = 1.3
    a2t = np.sqrt(k2 * (p2 * MPa) * v2t)
    M2t = w2t / a2t
    return H_0_p, h_1, p2, v2t, w2t, l2, a2t, M2t,h2t,s1, delta_H_c


def mars_opt(H_0, degree_of_reaction, c1t, fi_1_opt, h_1t_sopl, p1, w_1_opt,l1_opt):
    H_0_p_opt = H_0 * degree_of_reaction
    delta_H_c_opt = (c1t ** 2 / 2000) * (1 - fi_1_opt ** 2)
    h_1_opt =  h_1t_sopl + delta_H_c_opt
    point_22 = gas(P=p1, h=h_1_opt)
    s1_opt = point_22.s
    h2t_opt = h_1_opt - H_0_p_opt
    point_33 = gas(h=h2t_opt, s=s1_opt)
    p2_opt = point_33.P
    v2t_opt = point_33.v
    w2t_opt = np.sqrt(2 * H_0_p_opt * 1000 + w_1_opt ** 2)
    delta = 0.0035
    l2_opt = l1_opt + delta 
    k2 = 1.3
    a2t_opt = np.sqrt(k2 * (p2_opt * MPa) * v2t_opt)
    M2t_opt = w2t_opt / a2t_opt
    return H_0_p_opt, h_1_opt, p2_opt, v2t_opt, w2t_opt, l2_opt, a2t_opt, M2t_opt,h2t_opt,s1_opt, delta_H_c_opt




def mirana(l2,b_2,G,v2t,w2t,e_opt,D_average,H_0):
    n=50
    u = np.pi * D_average * n
    mu2 = 0.965 - 0.01 *(b_2/1000*l2)
    F2 = (G*v2t)/(mu2 * w2t)
    beta_2э = np.degrees(np.arcsin(F2 / (e_opt * np.pi * D_average * l2)))
    psi_1 = 0.96 - 0.014 * (b_2/(1000*l2))
    w2 = w2t*psi_1
    beta_2 = np.degrees(np.arcsin((mu2/psi_1)*np.sin(np.radians(beta_2э))))
    c_2 = np.sqrt(w2 ** 2 + u ** 2 - 2 * w2 * u * np.cos(np.radians(beta_2)))
    alfa_2 = np.degrees(np.arccos((w2*(np.cos(np.radians(beta_2)))-u)/c_2))
    delta_Hвс = c_2 ** 2 / (2* 1000)
    delta_H_p = (w2t ** 2 / 2000) * (1 - psi_1 ** 2) 
    E_0 = H_0
    
    return mu2, F2,beta_2э,delta_Hвс, delta_H_p, beta_2, E_0, c_2,alfa_2, w2 


def ogremage(E_0, fi_1, delta_Hвс,delta_H_p, c1, c_2, c1t,alfa1, alfa_2, D_average,delta_H_c_opt):
    n=50
    u = np.pi * D_average * n
    eff_E = (E_0 - delta_H_c_opt  - delta_H_p - 1 * delta_Hвс) / E_0
    eff_u = (u * (c1 * np.cos(np.radians(alfa1)) + c_2 * np.cos(np.radians(alfa_2)))) / (E_0*1000)
    delta_eff = ((eff_E-eff_u)/eff_E) * 100
    return eff_E, eff_u, delta_eff



def nechrophose(D_average, eff_E, eff_u):
    fig, ax = plt.subplots(figsize=(8,8))
    plt.title("График зависимости относительного лопаточного КПД от среднего диаметра") 
    plt.xlabel("D_average, м") 
    plt.ylabel("η_ол, %")     
    ax.plot(D_average,eff_E, label = 'eff_E(D_average)',color ="violet")
    ax.plot(D_average,eff_u, label ='eff_u(D_average)',color ="black")
    plt.grid()
    ax.legend()




def puck(D_average_opt, e_opt, b1,alfa_1э):
    t1_opt = 0.8
    z11 =(np.pi * D_average_opt * e_opt)*1000/ (b1 * t1_opt)
    r=int(z11)
    if r%2 == 0:
        z1=r
    else:
        z1=int(r)+1
    t1_optt = (np.pi * D_average_opt * e_opt)*1000/(b1 * z1)
    if t1_optt>0.72 and t1_optt<0.87:
        return alfa_1э - 16 * (t1_optt - 0.75) + 23.1
    elif t1_optt<0.72 and t1_optt>0.87:
        raise "Значение t1_optt не входит в заданный промежуток"



def pudge(D_average_opt, b_2,beta_2э):
    t2_opt = 0.68
    z22 = (np.pi * D_average_opt)*1000/ (b_2 * t2_opt)
    y = int(z22)
    if y%2 == 0:
        z2=y
    else:
        z2=int(y)+1
    t2_optt = (np.pi * D_average_opt)*1000/ (b_2 * z2)
    if t2_optt>0.6 and t2_optt<0.75:
        return beta_2э - 12.8 * (t2_optt - 0.65) + 58.01
    elif t2_optt<0.6 and t2_optt>0.75:
        raise "Значение t2_optt не входит в заданный промежуток"



def riki(points):
    fun = pd.read_csv(points)
    x = fun['x'].values
    y = fun[' y'].values
    func = interpolate.interp1d(x,y)
    return func
    

    
def rubick(M1t, b1, l1_opt, depth=0, max_depth=10):
    interp_func_prof_loss_s = riki('nyashka.csv')
    y_prof_s = interp_func_prof_loss_s(M1t)*10**(-2)
    
    interp_func_summ_loss_s = riki('timarakov.csv')
    y_summ_s = interp_func_summ_loss_s(b1/(1000*l1_opt))*10**(-2)
    konc_s = (y_summ_s - y_prof_s)
    fi_s = (1-(y_summ_s))**0.5
    return y_prof_s, y_summ_s, konc_s, fi_s



def silencer(M2t,b2,l2_opt):
    interp_func_prof_loss_w = riki('lp.csv')
    y_prof_w = interp_func_prof_loss_w(M2t)*10**(-2)
    y_summ_w = ((8*(b2/l2_opt)/1000)+6)*10**(-2)
    konc_w = (y_summ_w - y_prof_w)
    psi = (1-(y_summ_w))**0.5
    return y_prof_w, y_summ_w, konc_w, psi



def skymage(fi_, summ_loss, prof_loss, konc, psi, summ_loss_w, prof_loss_w, konc_w):
    d = {
    "Профильные": [prof_loss,prof_loss_w],
    "Суммарные": [summ_loss,summ_loss_w],
    "Концевые": [konc,konc_w],
    "Коэффициент скорости":[fi_, psi]
    }
    table = pd.DataFrame(d,index=["Потери в сопловой решетке","Потери в рабочей решетке"])
    return table


def u_cf(H_0):
    n=50
    u = np.pi * D_average * n
    cf = np.sqrt(2000 * H_0)
    u_on_cf = u / cf
    return u_on_cf

def plot_u_cf(H_0,D_average,eff_E,eff_u):
    n=50
    u = np.pi * D_average * n
    cf = np.sqrt(2000 * H_0)
    u_on_cf = u / cf
    fig, ax = plt.subplots(figsize=(8,8))
    plt.title("Относительный лопаточный КПД")
    plt.xlabel("u_on_cf")
    plt.ylabel("η,%")
    ax.plot(u_on_cf, eff_E, label='eff_E(u_on_cf)', color ='green')
    ax.plot(u_on_cf,eff_u, label='eff_u(u_on_cf)', color ='red')
    plt.grid()
    ax.legend()



def plot_triangle(w_1, c1, w2, c_2, alfa1, beta_2,D_average_opt):
    n=50
    u_opt = np.pi * D_average_opt * n
    sin_alfa1 = np.sin(np.radians(alfa1))
    cos_alfa1 = np.cos(np.radians(alfa1))
    sin_beta_2 = np.sin(np.radians(beta_2))
    cos_beta_2 = np.cos(np.radians(beta_2))

    c1_plot = [[0, -c1 * cos_alfa1], [0, -c1 * sin_alfa1]]
    u1_plot = [[-c1 * cos_alfa1, -c1 * cos_alfa1 + u_opt], [-c1 * sin_alfa1, -c1 * sin_alfa1]]
    w1_plot = [[0, -c1 * cos_alfa1 + u_opt], [0, -c1 * sin_alfa1]]
    w2_plot = [[0, w2 * cos_beta_2], [0, -w2 * sin_beta_2]]
    u2_plot = [[w2 * cos_beta_2, w2 * cos_beta_2 - u_opt], [-w2 * sin_beta_2, -w2 * sin_beta_2]]
    c2_plot = [[0, w2 * cos_beta_2 - u_opt], [0, -w2 * sin_beta_2]]

    fig, ax = plt.subplots(1, 1, figsize=(15, 5))
    ax.plot(c1_plot[0], c1_plot[1], label='c_1', c='orange')
    ax.plot(u1_plot[0], u1_plot[1], label='u_1', c='cyan')
    ax.plot(w1_plot[0], w1_plot[1], label='w_1', c='indigo') 
    ax.plot(w2_plot[0], w2_plot[1], label='w_2', c='green')
    ax.plot(u2_plot[0], u2_plot[1], label='u_2', c='blue')
    ax.plot(c2_plot[0], c2_plot[1], label='c_2', c='red')
    ax.set_title("Треугольник скоростей",)
    ax.legend()





def sniper(c1,c2,alfa_1,alfa_2,w1,w2,beta_1,beta_2):
    table = pd.DataFrame({
        "Абсолютная скорость": [c1, c2],
        "Абсолютный угол": [alfa_1, alfa_2],
        "Относительная скорость": [w1, w2],
        "Относительный угол": [beta_1, beta_2],
        "Треугольник скоростей": ["На входе", "На выходе"],
    }).set_index(["Треугольник скоростей"])
    return table


def prichina_tryaski(values, ax_name):
    fig, ax = plt.subplots(1, 1, figsize=(15,5))
    x = list(range(1, len(values) + 1))
    print(f"[DEBUG] Длина x: {len(x)}, Длина values: {len(values)}")  # Отладочная
    ax.plot(x, values,  marker='o')
    ax.set_xlabel("Номер ступени")
    ax.set_ylabel(ax_name)
    ax.grid()

def blink_na_kuhnyu(H_0, D_average_opt, eff, degree_of_reaction, F1, l2_opt, E_0, in_mass_flow, e_opt_opt, alfa_1э ,b_2, beta_ust, delta_H_c_opt, delta_H_p_opt, delta_Hвс_opt):
    n=50
    u_opt = np.pi * D_average_opt * n
    c_f = (2000*H_0) ** 0.5
    d_p = D_average_opt + l2_opt
    mu_a = 0.5
    delta_a =0.0025
    mu_r = 0.75
    delta_r = 0.001 * d_p
    z = 2
    a = 1/((mu_a * delta_a)**2)
    b = z/((mu_r * delta_r)**2)
    delta_e = (a + b) ** (-0.5)
    ksi_ub = ((np.pi * d_p * delta_e * eff)/F1)*(degree_of_reaction + 1.8 * ((l2_opt / D_average_opt))**0.5)
    
    delta_Hu = ksi_ub * E_0

    
    
    k_tr = 0.7*(10**(-3))
    ksi_tr = (k_tr * (D_average_opt ** 2)) * ((u_opt /c_f)**3)
    delta_Htr = ksi_tr * E_0

    k_v = 0.065
    m = 1
    ksi_v = ((k_v / (1 / np.sin(alfa_1э))) * ((1-e_opt_opt)/e_opt_opt)*((u_opt/c_f)**3)) * m
               
    B2 = b_2/1000 * np.sin(np.radians(beta_ust))
    
    i = 4
    ksi_segm = 0.25 * ((B2 * l2_opt)/F1) * (u_opt /c_f) * eff * i
    ksi_parc = ksi_v + ksi_segm
    delta_Hparc = ksi_parc * E_0
    H_i = E_0  -  delta_H_c_opt- delta_H_p_opt - delta_Hвс_opt - delta_Hu - delta_Htr - delta_Hparc
    ef_oi = H_i / E_0
    N = in_mass_flow * H_i           
    return H_i, ef_oi, N, ksi_segm, delta_Hu, delta_Hparc, delta_Htr 
def bkb(G, H_0, eff_E_opt,l2_opt, b2,e_opt_opt,D_average_opt,W_min_atl,b_2_atl):
    n=50
    u_opt = np.pi * D_average_opt * n
    W_min = W_min_atl * ((b2/b_2_atl)**3)
    bkb = (G * H_0 * 1000 * l2_opt * eff_E_opt) / (2 * u_opt * 214 * W_min * e_opt_opt)
    bkb_izg = bkb/(10**6)
    w = 2 * np.pi  * n
    bkb_r =(0.5*7800*(w**2)*D_average_opt * l2_opt)/(10**6)         
    return bkb_izg, bkb_r

def swen(root_dor, veernost):
    return root_dor + (1.8 / (veernost + 1.8))

def get_u_cf(dor,alfa1_opt,fi_s):
    cos = np.cos(np.deg2rad(alfa1_opt))
    return fi_s * cos / (2 * (1 - dor) ** 0.5)

def teches(diameter, u_cf,n):
    first = (diameter / u_cf) ** 2
    second = (n / 50) ** 2
    return 12.3 * first * second


def tinker(h2t_opt,delta_H_p_opt,delta_Hвс_opt,delta_Hu,delta_Htr,delta_Hparc,p2_opt,pz,internal_efficiency):
    h_0 = h2t_opt + delta_H_p_opt + delta_Hвс_opt + delta_Hu + delta_Htr + delta_Hparc
    point_0_no_reg = gas(P=p2_opt, h = h_0)
    point_zt = gas(P=pz*unit, s=point_0_no_reg.s)
    full_heat_drop = point_0_no_reg.h - point_zt.h
    actual_heat_drop = full_heat_drop * internal_efficiency
    hz = h_0 - actual_heat_drop
    point_z = gas(P=pz*unit, h=hz)
    return point_z,full_heat_drop, point_0_no_reg



def templarka(x,D_average_opt,delta_diam,blade_length_2,point_z,point_2):
    avg_diam_1 = D_average_opt - delta_diam
    root_diameter = avg_diam_1 - blade_length_2
    return x ** 2 + x * root_diameter - avg_diam_1 * blade_length_2 * point_z.v / point_2.v


def tiny(left, right, x):
    return (right - left) * x + left


def vinomancer(
    D_average_opt,
    delta_diam,
    blade_length_2,
    internal_efficiency,
    full_heat_drop,
    n_stages,
    root_reaction_degree,
    alfa1_opt,
    fi_s,
    n,
    blade_length_z
    ):
    avg_diam_1 = D_average_opt - delta_diam
    root_diameter = avg_diam_1 - blade_length_2
    x = np.cumsum(np.ones(n_stages) * 1 / (n_stages - 1)) - 1 / (n_stages - 1)
    avg_diam_2 = root_diameter + blade_length_z
    diameters = tiny(avg_diam_1, avg_diam_2, x)
    blade_lengths = tiny(blade_length_2, blade_length_z, x)
    veernosts = diameters / blade_lengths
    reaction_degrees = root_reaction_degree + (1.8 / (veernosts + 1.8))
    u_cf = fi_s * np.cos(np.deg2rad(alfa1_opt)) / (2 * (1 - reaction_degrees) ** 0.5)
    first = (diameters / u_cf) ** 2
    second = (n / 50) ** 2
    heat_drops = 12.3 * first * second
    output_speed_coeff_loss = np.full_like(heat_drops, 0.95)
    output_speed_coeff_loss[0] = 1
    actual_heat_drops = output_speed_coeff_loss * heat_drops
    mean_heat_drop = np.mean(actual_heat_drops)
    reheat_factor = 4.8 * 10 ** (-4) * (1 - internal_efficiency) * full_heat_drop * (n_stages - 1) / n_stages
    bias_1 = full_heat_drop * (1 + reheat_factor) - np.sum(actual_heat_drops)
    bias = bias_1 / n_stages
    new_actual_heat_drop = actual_heat_drops + bias
    n_st=full_heat_drop*(1+reheat_factor)/mean_heat_drop
    return new_actual_heat_drop, diameters,blade_lengths,veernosts,reaction_degrees,u_cf,n_st

def prichina_tryaski(values, ax_name):
    fig, ax = plt.subplots(1, 1, figsize=(15,5))
    x = list(range(1, len(values) + 1))  # Динамический расчет
    ax.plot(x, values,  marker='o')
    ax.set_xlabel("Номер ступени")
    ax.set_ylabel(ax_name)
    ax.grid()


def zeus(
    D_average_opt,
    delta_diam,
    blade_length_1,
    veernost_1,
    root_reaction_degree,
    n,
    point_0_no_reg,
    in_mass_flow,
    discharge_coefficient,
    alfa1_opt,    
    overlapping,
    fi_s_value
    ):
    if isinstance(fi_s_value, tuple):
        raise TypeError("fi_s_value должен быть числом, а не кортежем!")
    avg_diam_1 = D_average_opt - delta_diam
    while not np.isclose(avg_diam_1 / blade_length_1, veernost_1, rtol=0.01):
        veernost_1 = avg_diam_1 / blade_length_1
        avg_reaction_degree_1 = root_reaction_degree + (1.8 / (veernost_1 + 1.8))
        u_cf_1 = float(fi_s_value) * np.cos(np.deg2rad(alfa1_opt)) / (2 * (1 - avg_reaction_degree_1) ** 0.5)
        first = (avg_diam_1 / u_cf_1) ** 2
        second = (n / 50) ** 2
        heat_drop_1 = 12.3 * first * second/1000
        h1 = point_0_no_reg.h - heat_drop_1
        point_2 = gas(h=h1, s=point_0_no_reg.s)
        upper = in_mass_flow * point_2.v * u_cf_1
        lower = discharge_coefficient * np.sin(np.deg2rad(alfa1_opt)) * n * (np.pi * avg_diam_1) ** 2 * (1 - avg_reaction_degree_1) ** 0.5
        blade_length_1 = upper / lower
        blade_length_2 = blade_length_1 + overlapping
    return avg_diam_1 / blade_length_1,blade_length_2,point_2







def wichdoctor(point_0_no_reg,point_z):
    table = pd.DataFrame({
        "Давление": [point_0_no_reg.P, point_z.P],
        "Энтальпия": [point_0_no_reg.h, point_z.h],
        "Температура": [point_0_no_reg.T ,point_z.T],
        "Энтропия": [point_0_no_reg.s, point_z.s ],
        "Точка процесса": ["0","За ЦВД"],
    }).set_index(["Точка процесса"])
    return table


def weawer(
    _Point_0,
    Point_0,
    point_1_,
    point_1t_,
    point_0_no_reg,
    point_2_t
):
    table = pd.DataFrame({
        "Давление P, МПа": [_Point_0.P, Point_0.P, point_1t_.P, point_1_.P, point_2_t.P, point_0_no_reg.P],
        "Температура T, К": [_Point_0.T, Point_0.T, point_1t_.T, point_1_.T, point_2_t.T, point_0_no_reg.T],
        "Удельный объем v, м^3/кг": [_Point_0.v, Point_0.v, point_1t_.v, point_1_.v, point_2_t.v, point_0_no_reg.v],
        "Энтальпия h, кДж/кг": [_Point_0.h, Point_0.h, point_1t_.h, point_1_.h, point_2_t.h, point_0_no_reg.h],
        "Энтропия s, кДж/(кг*K)":[_Point_0.s, Point_0.s, point_1t_.s, point_1_.s, point_2_t.s, point_0_no_reg.s],
        "Точка": ["0'","0","1t", "1", "2t","2"],
    }).set_index(["Точка"])
    return table





def voidspirit(l1_opt,l2_opt):
    table = pd.DataFrame({
        "Высота,м": [l1_opt, l2_opt],
        "Тип лопатки": ["Сопловая лопатка", "Рабочая лопатка"],
    }).set_index(["Тип лопатки"])
    return table
