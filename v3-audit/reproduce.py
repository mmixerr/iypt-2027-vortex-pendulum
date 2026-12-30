"""Independent check in SI, Python 3.9+, no packages. All outputs are synthetic.
python reproduce.py [path/to/V2/sweep.csv]
Model, scenario coefficients and baseline numbers from V2 pp. 6-14.
"""
from pathlib import Path
from math import pi, sqrt, hypot
import csv, sys
D,h,d,m,rg,I,rho,g,nu=.025,.050,.320,.105,.280,.0084,1000.,9.81,1e-6
a=d-h
b=(d+a)/2
S=pi*D*D/4
J2=(d**3-a**3)/3
K=m*g*rg-rho*g*(S*(d*d-a*a)/2-pi*D**4/64)
E=I+rho*S*J2
wn=sqrt(K/E)
fn=wn/(2*pi)

def predict(ur,st,k=12.,n=120):
    U=ur*fn*D
    R=U*D/nu
    w=2*pi*st*U/D
    c=.08*E*wn+rho*D*U*J2/2
    lift=.5*rho*U**2*D*h*b*.25
    A0=1000*b*lift/hypot(K-E*w*w,c*w)
    # state y [m] at b, velocity [m/s], q, dq/dt [1/s]
    def F(y,v,q,p):
        acc=(.5*b*lift*q-c*v-K*y)/E
        return (v,acc,p,k*acc/D-.3*w*(q*q-1)*p-w*w*q)
    dt=1/(n*fn)
    state=(0.,0.,2.,0.)
    times=[]; minima=[]; maxima=[]
    for i in range(200*n):
        y,v,q,p=state
        def at(deriv,step):
            return F(*(s+step*x for s,x in zip(state,deriv)))
        u1=F(*state);u2=at(u1,dt/2);u3=at(u2,dt/2);u4=at(u3,dt)
        new=tuple(s+dt*(a+2*b+2*c+d)/6 for s,a,b,c,d in zip(state,u1,u2,u3,u4))
        if i>=120*n:
            if y<0<=new[0]:times.append((i-y/(new[0]-y))*dt)
            if v*new[1]<0:
                t=-v/(new[1]-v)
                peak=y+dt*t*v/2
                (maxima if v>0 else minima).append(peak)
        state=new
    fy=(len(times)-1)/(times[-1]-times[0])
    amp=500*(sum(maxima)/len(maxima)-sum(minima)/len(minima))
    return [ur,st,k,n,U,R,w/(2*pi),A0,fy,amp,fy*D/U]

def main():
    rows=[predict(u,s) for u in (4.,5.,6.,7.,11.) for s in (.15,.18,.20)]
    rows.extend([predict(6,.20,0.),predict(6,.20,n=240),predict(11,.20,n=240)])
    base=next(r for r in rows if r[:2]==[6.,.2])
    assert abs(fn-.72307281)<1e-7
    assert abs(base[8]-.74625007)<2e-6
    assert abs(base[8]-rows[-2][8])<2e-6
    assert abs(rows[14][8]-rows[-1][8])<1e-5
    if len(sys.argv)>1:
        with open(sys.argv[1],encoding='utf-8-sig') as f:
            old={float(r['Ur']):r for r in csv.DictReader(f)}
        for r in rows[:12]:
            if r[1]!=.2:continue
            for key,idx,tol in [('Re',5,1e-5),('f_forced_Hz',6,1e-7),
                ('A_forced_mm',7,1e-6),('fy_Hz',8,2e-6)]:
                assert abs(float(old[r[0]][key])-r[idx])<tol,(r,key)
        print('V2 sweep: 4 speeds x 4 quantities verified.')
    print('K,E,f0',K,E,fn)
    header='Ur St kappa steps U_m_s Re f_fixed_linear_Hz A0_mm f_body_Hz A_half_range_mm f_body_D_over_U'.split()
    with Path(__file__).with_name('scenarios.csv').open('w',newline='',encoding='utf8') as f:
        out=csv.writer(f);out.writerow(header)
        for r in rows:out.writerow([format(v,'.9g') for v in r])
    print('U at crossing, St=.15,.18,.20:',[D*fn/s for s in (.15,.18,.2)])
    print('St uncertainty corresponding to 0.0427 Hz:',.0427*D/base[4])
if __name__=='__main__':main()
