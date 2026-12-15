"""Rational preprocessing and driver for the PC-90036 upper certificate."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

TARGET = F(21, 50)
S = TARGET**2
A = 4*S
T = 2 - 10*S
N = 48
Q = 2**23
H = 2**16
PREC = 10**16


def down(x):
    if x < 0:
        raise ArithmeticError("negative radicand")
    return F(isqrt(int(x*PREC**2)), PREC)


def up(x):
    return down(x) + F(1, PREC)


def ceiling(x):
    return -((-x)//1)


def slice_bounds(j):
    L, R = T*j/N, T*(j+1)/N
    b0, b1 = 2*S+L, 2*S+R
    D = T-L
    top = A+D
    tilt = (up(1+12*D/(6*down(F(2))*A))-1)/6
    if not (0 <= tilt < F(1,20)):
        raise ArithmeticError("tilt")
    c = up(R*(D+(6*tilt+18*tilt**2)*top))/(1-F(363,100)*tilt)
    # Variance and individual energy bounds, with a positive lower trace.
    trlo = L+(T-R-3*tilt**2*top)/4
    if trlo < 0:
        raise ArithmeticError("trace")
    var = (4*up(R**2+D**2/16+c**2/2-trlo**2/4)/3+tilt**2*top)**2
    rad = up(3*var/4)
    low, high = max(0,b0/4-rad), b1/4+rad
    for _ in range(6):
        row = F(1,2)-low
        low = max(low,max(0,down(S*(1-row/A))-c*up(row)/A)**2)
    if not (F(1,1000) < low < high < F(2,5)):
        raise ArithmeticError("row range")
    # Fourier radii for the rescaled rows.
    ra = D+3*tilt**2*top
    rb = R
    def mixed(i):
        u = tilt*i/64
        norm = up(R*(D+(6*u+18*u**2)*top))/(1-F(363,100)*u)
        return ceiling(Q*up(F(2))*(norm+F(3,2)*u**2*up((2*A+D)*b1)))
    neg = tilt*max(0,3-(1-4*tilt**2)/high)
    return (int(H*b0),ceiling(H*b1),int(H*low),ceiling(H*high),
            ceiling(var*(4*H)**2),ceiling(Q*tilt),ceiling(Q*neg),
            ceiling(Q*D),ceiling(Q*rb),mixed(64),
            *(mixed(i) for i in range(65)),
            *(int(Q*6*A*tilt*i/64) for i in range(65)))


def main():
    root = Path(__file__).resolve().parent
    lines = [" ".join(map(str,slice_bounds(j))) for j in range(N)]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"verify"
        subprocess.run(["g++","-std=c++17","-O3","-fopenmp",
                        str(root/"verify.cpp"),"-o",str(exe)],check=True)
        subprocess.run([str(exe)],input="\n".join(lines)+"\n",text=True,check=True)
    print('{"verified":true,"problem":"PC-90036","strict_upper":"21/50","slices":48}')


if __name__ == "__main__":
    main()
