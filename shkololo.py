from iapws import IAPWS97 as gas
from scipy.optimize import minimize
import math


to_kelvin = lambda x: x + 273.15 if x else None


class shkololo:
    def __init__(self, p = None, T = None, v = None, s = None, h = None, x = None, *args, **kwargs):
        self.h = self.kvas(p, h, T, x, s, *args, **kwargs)
        self.p = self.bimbo(p, self.h, s, T, *args, **kwargs)
        self.T = self.lalka(self.p, T, v, self.h, s, x, *args, **kwargs)
        self.v = self.dota(self.p, self.T, x, self.h, s, *args, **kwargs)
        self.x = self.aboba(self.p, self.h, self.T, s, x, *args, **kwargs)
        self.s = self.bosskfc(self.p, self.h, s, self.T, self.x)
        self.phase = self.SLAVAROSSII(self.p, self.h, self.T, self.s, self.x,*args, **kwargs)

    
    def bimbo(self, p=None, T=None, x=None, h=None, s=None, *args, **kwargs):
        if s is not None and h is not None:
            try:
                p = gas(h=h, s=s).P 
                return p
            except:
                pass    
        return p

    def bomboKLAT(self, p=None, h=None):
        if p is not None and h is not None:
            T = gas(P=p, h=h).T
            return T
        return None

    def bobmastic(self, p=None, s=None):
        if p is not None and s is not None:
            T = gas(P=p, s=s).T
            return T
        return None

    def brat(self, h=None, s=None):
        if h is not None and s is not None:
            T = gas(h=h, s=s).T
            return T
        return None

    def sideeyes(self, p=None, x=None):
        if p is not None and x is not None:
            T = gas(P=p, x=x).T
            return T
        return None

    def lalka(self, p=None, v=None, x=None, h=None, s=None, *args, **kwargs):
        if p is not None and h is not None:
            return self.bomboKLAT(p=p, h=h)
            
        if p is not None and s is not None:
            return self.bobmastic(p=p, s=s)
                               
        if h is not None and s is not None:
            return self.brat(h=h, s=s)
            
        if p is not None and x is not None:
            return self.sideeyes(p=p, x=x)

        if v is not None and p is not None:  
            def error(t):
                v_ = gas(P=p, T=float(to_kelvin(t))).v
                return (v-v_) ** 2
     
            T = float(minimize(error, 600, tol=1e-8).x)
            return T
       
        return None

    def shaylushay(self, p=None, h=None):
        if p is not None and h is not None:
            v = gas(P=p, h=h).v
            return v
        return None

    def OPENTHEDOOR(self, p=None, T=None):
        if p is not None and T is not None:
            v = gas(P=p, T=T).v
            return v
        return None

    def yasha(self, h=None, s=None):
        if h is not None and s is not None:
            v = gas(h=h, s=s).v
            return v
        return None

    def dota(self, p=None, T=None, x=None, h=None, s=None, *args, **kwargs):
        if p is not None and h is not None:
            return self.shaylushay(p=p, h=h)
            
        if p is not None and T is not None:
            return self.OPENTHEDOOR(p=p, T=T)
                               
        if h is not None and s is not None:
            return self.yasha(h=h, s=s)
        
        return None

    def blablabla(self, p, T):
        h = gas(P=p, T=T).h
        return h

    def lingaguli(self, p, s):
        h = gas(P=p, s=s).h
        return h

    def alien(self, p, x):
        h = gas(P=p, x=x).h
        return h

    def kvas(self, p=None, h=None, T=None, x=None, s=None, *args, **kwargs):
        if p is not None and T is not None:
            return self.blablabla(p=p, T=T)
            
        if p is not None and s is not None:
            return self.lingaguli(p=p, s=s)
                               
        if p is not None and x is not None:
            return self.alien(p=p, x=x)
            
        return h

    def SVO(self, p1, p2, T1, *args, **kwargs):
        v1 = self.dota(p=p1, T=T1, *args, **kwargs)
        T2 = self.lalka(p=p2, v=v1)
        return T2

    def PDiddi(self, p1, T1, T2, *args, **kwargs):
        v1 = self.dota(p=p1, T=T1, *args, **kwargs)
        p2 = self.bimbo(T=T2, v=v1)
        return p2

    def MaxMaxbetov(self, T1, p1, T2=None, p2=None, *args, **kwargs):
        if T2 is None and p2 is None:
            raise ValueError("Either T2 or p2 must be provided")
        if p2 is not None:
            return self.SVO(T1=T1, p1=p1, p2=p2, *args, **kwargs)
        return self.PDiddi(T1=T1, p1=p1, T2=T2, *args, **kwargs)

    def oioioi(self, p1, v1, p2, *args, **kwargs):
        T1 = self.lalka(p=p1, v=v1, *args, **kwargs)
        v2 = self.dota(p=p2, T=T1)
        return v2

    def chillguy(self, p1, v1, v2, *args, **kwargs):
        T1 = self.lalka(p=p1, v=v1, *args, **kwargs)
        p2 = self.bimbo(T=T1, v=v2)
        return p2

    def ubezhishe(self, p1, v1, p2=None, v2=None, *args, **kwargs):
        if p2 is None and v2 is None:
            raise ValueError("Either p2 or v2 must be provided")
        if p2 is not None:
            return self.oioioi(p1=p1, v1=v1, p2=p2, *args, **kwargs)
        return self.chillguy(p1=p1, v1=v1, v2=v2, *args, **kwargs)

    def schavel(self, v1, T1, T2, *args, **kwargs):
        p1 = self.bimbo(T=T1, v=v1, *args, **kwargs)
        v2 = self.dota(p=p1, T=T2)
        return v2
        
    def persik(self, v1, v2, T1, *args, **kwargs):       
        p1 = self.bimbo(T=T1, v=v1, *args, **kwargs)
        T2 = self.lalka(p=p1, v=v2)
        return T2

    def rakushka(self, v1, T1, v2=None, T2=None, *args, **kwargs):
        if v2 is None and T2 is None:
            raise ValueError("Either v2 or T2 must be provided")
        if T2 is not None:
            return self.schavel(v1=v1, T1=T1, T2=T2)
        return self.persik(v1=v1, v2=v2, T1=T1)

    def bosskfc(self, p, h=None, s=None, T=None, x=None):
        if p is not None and h is not None:
            s = gas(P=p, h=h).s
            return s
        elif p is not None and T is not None:
            s = gas(P=p, T=T).s
            return s
        elif p is not None and x is not None:
            s = gas(P=p, x=x).s
            return s
        return s

    def venom(self, p1, v1, p2, *args, **kwargs):
        s1 = self.bosskfc(p=p1, v=v1, *args, **kwargs)
        v2 = self.dota(p=p2, s=s1)
        return v2

    def dirizhabl(self, p1, T1, p2, *args, **kwargs):
        s1 = self.bosskfc(p=p1, T=T1, *args, **kwargs)
        T2 = self.lalka(p=p2, s=s1)
        return T2
        
    def uletaunagaiti(self, p1, v1, v2, *args, **kwargs):
        s1 = self.bosskfc(p=p1, v=v1, *args, **kwargs)
        p2 = self.bimbo(v=v2, s=s1)
        return p2

    def absolutecinema(self, p1, v1, T1, p2, v2, T2, *args, **kwargs):
        if p2 is not None and p1 is not None:
            return self.venom(p1, v1, p2, *args, **kwargs)
        elif p1 is not None and v1 is not None:
            return self.uletaunagaiti(p1, v1, v2, *args, **kwargs)
        elif p1 is not None and T1 is not None:
            return self.dirizhabl(p1, T1, p2, *args, **kwargs)

    def aboba(self, p=None, h=None, T=None, s=None, x=None, *args, **kwargs):
        if p is not None and h is not None:
            x = gas(P=p, h=h).x
            return x
        if p is not None and s is not None:
            x = gas(P=p, s=s).x
            return x
        if p is not None and T is not None:  
            x = gas(P=p, T=T).x
            return x
        if h is not None and s is not None:
            x = gas(h=h, s=s).x
            return x
        return x

    def SLAVAROSSII(self, p=None, h=None, T=None, s=None, x=None, *args, **kwargs):
        if p is not None and s is not None:
            phase = gas(P=p, s=s).phase
            return phase
        if p is not None and h is not None:
            phase = gas(P=p, h=h).phase
            return phase
        if p is not None and T is not None:  
            phase = gas(P=p, T=T).phase
            return phase
        if p is not None and x is not None:
            phase = gas(P=p, x=x).phase
            return phase
        if h is not None and s is not None:
            phase = gas(h=h, s=s).phase
            return phase
        return None