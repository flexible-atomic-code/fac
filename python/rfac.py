#
#   FAC - Flexible Atomic Code
#   Copyright (C) 2001-2015 Ming Feng Gu
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this program. If not, see <http://www.gnu.org/licenses/>.
#

# the read_*** functions were written by Keisuke Fujii of Kyoto Univ.

import numpy as np
from numpy import *
try:
    import pylab
    from pylab import *
except:
    pass

from collections import OrderedDict
import struct
from sys import version_info
from pfac import fac
from pfac import const,consts
from pfac import util
import os, datetime
from multiprocessing import Pool, cpu_count

def irs(a):
    a = a.split(',')
    r = []
    for b in a:
        b = b.split('-')
        if len(b) == 1:
            r.append(int(b[0]))
        else:
            i0 = int(b[0])
            i1 = int(b[1])
            for i in range(i0, i1+1):
                r.append(i)
    return r

def e2v(e, m=0):
    if (m == 0):
        k = e/const.Hartree_eV;
        k = 2.0*k*(1.0 + 0.5*const.Alpha**2*k);
        k = const.Alpha**2*k;
        k = np.sqrt(k/(1.0+k));
        k /= const.Alpha;
        k *= const.RBohr*1e-8*const.Rate_AU*1E-10;
    else:
        m = const.Mp_keV*m/const.Me_keV;
        k = e/const.Hartree_eV;
        k = 2.0*m*k*(1.0+0.5*const.Alpha**2*k/m);
        k = const.Alpha**2*k;
        k = np.sqrt(k/(m*m+k));
        k /= const.Alpha;
        k *= const.RBohr*1e-8*const.Rate_AU*1E-10;  

    return k

def k2lj(k):
    l = abs(k)
    if k < 0:
        l = l-1
        j = 1
    else:
        j = -1
    return l,j

def lj2k(l, j):
    k = l
    if j > 0:
        k = -k-1
    return k

def cfgnr(nq):
    s = ''
    if len(nq) == 0:
        return s
    for n,k,q in nq:
        if q <= 0:
            continue
        if k < 0:
            c = 'a'
        else:
            c = fac.SPECSYMBOL[k]
        if type(q) == int:
            s += ' %d%s%d'%(n,c,q)
        else:
            s += ' %d%s%g'%(n,c,q)
    if len(s) == 0:
        return s
    return s[1:]

def nlq(s):
    if len(s) == 0:
        return 1,0,0
    
    i = 0
    n = 0
    l = -1
    q = 0
    while True:
        if s[i] == '[':
            n = int(s[:i])
            i += 1
            k = i
            while (s[i] != ']'):
                i += 1
                if i >= len(s):
                    break
            try:
                l = int(s[k:i])
            except:
                l = -1
            if i < len(s)-1:
                try:
                    q = int(s[i+1:])
                except:
                    q = float(s[i+1:])
            else:
                q = 1
            break
        elif not s[i].isdigit():
            n = int(s[:i])
            try:
                l = fac.SPECSYMBOL.index(s[i])
            except:
                l = -1
            if i < len(s)-1:
                try:
                    q = int(s[i+1:])
                except:
                    q = float(s[i+1:])
            else:
                q = 1
            break
        i += 1
        if i >= len(s):
            break
    return n,l,q

def nlqs(s):
    try:
        i = s.index('.')
        r = np.array([nlq(x) for x in s.split('.')])
    except:
        r = np.array([nlq(x) for x in s.split(' ')])    
    i = np.argsort(r[:,0]*100 + r[:,1])
    a = []
    for x in i:
        q = int(r[x,2])
        if r[x,2] == q:
            if q > 0:
                a.append((int(r[x,0]),int(r[x,1]),q))
        else:
            a.append((int(r[x,0]),int(r[x,1]),r[x,2]))
    if len(a) == 0:
        a = [(1,0,0)]
    return a

def jenl(c0, c1):
    r0 = nlqs(c0)
    r1 = nlqs(c1)
    n0 = len(r0)
    n1 = len(r1)
    i = 0
    j = 0
    k = ['', '', 0]
    ns = [0, 0]
    while i < n0 or j < n1:
        if i >= n0:
            x0 = list(r1[j])
            x0[2] = 0
            x1 = r1[j]
            j+=1
        elif j >= n1:
            x0 = r0[i]
            x1 = list(x1)
            x1[2] = 0
            i+=1
        else:
            x0 = list(r0[i])
            x1 = list(r1[j])
            kd = 0
            if x0[0] < x1[0]:
                x1 = x0.copy()
                x1[2] = 0
                i+=1
                kd = 1
            if x0[0] > x1[0]:
                x0 = x1.copy()
                x0[2] = 0
                j+=1
                kd = 1
            if x0[1] < x1[1]:
                x1 = x0.copy()
                x1[2] = 0
                i+=1
                kd = 1
            if x0[1] > x1[0]:
                x1 = x0.copy()
                x1[2] = 0
                j+=1
                kd = 1
            if kd == 0:
                i+=1
                j+=1
        if x0[2] > x1[2]:
            if k[0] == '':
                k[0]='%d%s'%(x0[0],fac.SPECSYMBOL[x0[1]])
                ns[0] = x0[0]
        elif x0[2] < x1[2]:
            if k[1] == '':
                k[1]='%d%s'%(x0[0],fac.SPECSYMBOL[x0[1]])
                ns[1] = x0[0]
    k[2] = 0
    for i in range(n0):
        if r0[i][0] > ns[0]:
            k[2] = r0[i][0]
    if k[2] > 0 and k[2] != r1[-1][0]:
        k = ['', '', 0]
        
    return k

def nqt(s):
    r = nlqs(s)
    return np.sum(x[-1] for x in r)

def nqs(r):
    nm = r[-1][0]
    nq = np.zeros(nm)
    for a in r:
        nq[a[0]-1] += a[2]
    w = np.where(nq > 0)[0]
    a = []
    for i in w:
        a.append((i+1,-1,nq[i]))
    return cfgnr(a)

def nstw(k, j, q, n=0):
    if j >= 0:
        return fac.ShellDegeneracy(j+1, q)
    if k >= 0:
        return fac.ShellDegeneracy(2*(k+1), q)
    if n > 0:
        return fac.ShellDegeneracy(2*n*n, q)
    return 0

def nstc(k, q):
    if q == 0:
        return 1
    qh = k+1
    qm = 2*qh
    if q > qm:
        return 0
    if q == qm:
        return 1
    if q > qh:
        q = qm-q
    if q > k:
        return k+1
    return q+1

def jsts(k, j, q):
    qm = j+1
    if q > qm:
        return []
    if q > qm/2:
        q = qm-q
    if q == 0:
        return [0,]
    if q == 1:
        return [j,]
    if q == 2:
        return [2*i for i in range(0,j,2)]
    if q == 3:
        if j == 5:
            return [3,5,9]
        if j == 7:
            return [3,5,9,7,11,15]
        return [3,5,7,9,9,11,13,15,17,21]
    if q == 4:
        if j == 7:
            return [0,4,4,8,8,10,12,16]
        return [0,0,4,4,6,8,8,8,10,12,12,12,14,16,16,18,20,24]

    return [9,3,5,7,9,11,13,15,17,21,1,5,7,9,11,13,15,17,19,25]

def nsts(k, j, q):
    if q == 0:
        return 1
    if j > 0:
        return len(jsts(k, j, q))

    qh = k+1
    qm = 2*qh
    if q > qm:
        return 0
    if q == qm:
        return 1
    if q > qh:
        q = qm-q
    if q == 1:
        if k == 0:
            return 1
        else:
            return 2
    if k == 0:
        return len(jsts(k, k+1, q))

    j1 = k-1
    j2 = k+1
    qm1 = j1+1
    qm2 = j2+1
    r = 0
    for q1 in range(q+1):
        q2 = q-q1
        if (q1 > qm1 or q2 > qm2):
            continue
        js1 = jsts(k, j1, q1)
        js2 = jsts(k, j2, q2)
        for i1 in js1:
            for i2 in js2:
                jmin = abs(i2-i1)
                jmax = abs(i2+i1)
                r += 1 + (jmax-jmin)//2
    return r

def csts(c):
    r = nlqs(c)
    n = 1
    for a in r:
        if a[1] >= 0:
            n *= nsts(2*a[1], 0, a[2])
    return n

def voigt_fwhm(gw, lw):
    return 0.5346*lw + np.sqrt(0.2166*lw**2 + gw**2)

def doppler_fwhm(ti, z=1, m=0.0):
    if m <= 0:
        m = fac.ATOMICMASS[z]
    return np.sqrt(8*np.log(2)*ti/(m*const.AMU*const.Me_eV))

def voigt(alpha, x):
    v = x/1.41421
    a=np.zeros(8)
    b=np.zeros(8)
    c=np.zeros(8)
    
    a[1]=122.607931777104326
    a[2]=214.382388694706425
    a[3]=181.928533092181549
    a[4]=93.155580458134410
    a[5]=30.180142196210589
    a[6]=5.912626209773153
    a[7]=0.564189583562615
    
    b[1]=122.607931773875350
    b[2]=352.730625110963558
    b[3]=457.334478783897737
    b[4]=348.703917719495792
    b[5]=170.354001821091472
    b[6]=53.992906912940207
    b[7]=10.479857114260399
    
    c[1]=0.5641641
    c[2]=0.8718681
    c[3]=1.474395
    c[4]=-19.57862
    c[5]=802.4513
    c[6]=-4850.316
    c[7]=8031.468
    
    n = len(v)
    H = np.zeros(n)
    vb = 2.5
    if (alpha <= .001):
        w = np.where(abs(v) >= vb)[0]
        if (len(w) > 0):
            v2   = v[w]* v[w]
            v3   = 1.0
            fac1 = c[1]
            fac2 = c[1] * (v2 - 1.0)
            for i in range(1,8):
                v3     = v3 * v2
                fac1 = fac1 + c[i] / v3
                fac2 = fac2 + c[i] / v3 * (v2 - i)
                
            H[w] = np.exp(-v2)*(1. + fac2*alpha**2 * (1. - 2.*v2)) + fac1 * (alpha/v2);
        w = np.where(abs(v) < vb)
    else:
        w = np.arange(0,n)
        
    if (len(w) > 0):
        p1 = alpha
        vw = v[w]
        o1 = -vw
        p2 = (p1 * alpha + o1 * vw)
        o2 = (o1 * alpha - p1 * vw)
        p3 = (p2 * alpha + o2 * vw)
        o3 = (o2 * alpha - p2 * vw)
        p4 = (p3 * alpha + o3 * vw)
        o4 = (o3 * alpha - p3 * vw)
        p5 = (p4 * alpha + o4 * vw)
        o5 = (o4 * alpha - p4 * vw)
        p6 = (p5 * alpha + o5 * vw)
        o6 = (o5 * alpha - p5 * vw)
        p7 = (p6 * alpha + o6 * vw)
        o7 = (o6 * alpha - p6 * vw)

        q1 = a[1] + p1 * a[2] + p2 * a[3] + p3 * a[4] + p4 * a[5] + p5 * a[6] + p6 * a[7];
        r1 =        o1 * a[2] + o2 * a[3] + o3 * a[4] + o4 * a[5] + o5 * a[6] + o6 * a[7];
        q2 = b[1] + p1 * b[2] + p2 * b[3] + p3 * b[4] +  p4 * b[5] + p5 * b[6] + p6 * b[7] + p7;
        r2 =        o1 * b[2] + o2 * b[3] + o3 * b[4] + o4 * b[5] + o5 * b[6] + o6 * b[7] + o7;

        H[w] = (q1 * q2 + r1 * r2) / (q2 * q2 + r2 * r2);
        
    return H;

def convd(xd, yd, s0, gw=None, lw=None, x0=None, x1=None):
    dx = s0/3.0
    xd = np.array(xd)
    yd = np.array(yd)
    if x0 is None:
        x0 = xd.min()-20.0*s0
    if x1 is None:
        x1 = xd.max()+20.0*s0
    x = np.arange(x0, x1, dx)
    y = np.zeros(len(x))
    p0 = 1.0/np.sqrt(2*np.pi)
    if lw is None:
        for i in range(len(xd)):
            s = s0
            if not gw is None:
                s = s0 + gw[i]
            p = p0/s
            t = (x-xd[i])/s
            w = np.nonzero((t > -20.0) & (t < 20.0))[0]
            if (len(w) > 0):
                y += p*yd[i]*np.exp(-0.5*t*t)
    else:
        for i in range(len(xd)):
            s = s0
            if not gw is None:
                s = s0 + gw[i]
            p = p0/s
            t = (x-xd[i])/s
            a = lw[i]/(1.414*s)
            y += p*yd[i]*voigt(a, t)
            
    return (x, y)

def _wrap_get_length(line0):
    """ Returns get_length functions for lev file, depending on the version """
    
    slice_lcomplex = slice(43, 75)
    slice_lsname = slice(76, 124)
    slice_lname = slice(125, None)
    if line0 != None and len(line0) > 65:
        n = line0[64:65]
        s = line0[65:66]
        if n.isdigit() and (s.isalpha() or s == '['):
            slice_lcomplex = slice(43, 64)
            slice_lsname = slice(64, 85)
            slice_lname = slice(85, None)

    def get_lcomplex(line):
        return line[slice_lcomplex].strip()

    def get_lsname(line):
        return line[slice_lsname].strip()

    def get_lname(line):
        return line[slice_lname].strip()

    return get_lcomplex, get_lsname, get_lname


def _read_value(lines, idx, cls):
    """
    Split the line of `idx` by '=' and cast the value,
    then return the value and the moved index (`idx+1`).
    """
    vals = lines[idx].split('=')
    if len(vals) > 1:
        val = cls(vals[1].strip())
    else:
        val = ''
    return val, idx+1

def _get_header(lines, idx=0):
    """Read fac file header."""
    header = {}
    a = lines[idx][4:-1].split('[')
    header['FAC'] = a[0]
    if len(a) > 1:
        a = a[1][:-1].split('.')
        header['nthreads'] = int(a[0])
        header['uta'] = int(a[1])
        header['utaci'] = int(a[2])
    else:
        header['nthreads'] = 0
        header['uta'] = 0
        header['utaci'] = 0
    idx += 1
    header['Endian'], idx = _read_value(lines, idx, int)
    header['TSess'], idx = _read_value(lines, idx, int)
    header['Type'], idx = _read_value(lines, idx, int)
    header['Verbose'], idx = _read_value(lines, idx, int)
    key = lines[idx].split('\t')[0]
    header[key], idx = _read_value(lines, idx, float)
    a = key.split(' ')
    header['asym'] = a[0]
    header['Z'] = int(header[key])
    header['NBlocks'], idx = _read_value(lines, idx, int)
    return header, idx

def read_lev(filename):
    """ read *a.lev / *a.en file. """
    with open(filename, 'r') as f:
        lines = f.readlines()

    # 1. parse header
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()

    # 2. parse E0
    ind, e0 = lines[idx].split('=')[-1].split(',')
    header['E0_index'] = int(ind)
    header['E0'] = float(e0)
    idx += 2
    if idx + 3 < len(lines):
        line0 = lines[idx + 3]
    else:
        line0 = None
    get_lcomplex, get_lsname, get_lname = _wrap_get_length(line0)

    # 3. parse blocks
    blocks = []
    while idx < len(lines):
        # skip empty lines
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        nlev, idx = _read_value(lines, idx, int)
        idx += 1

        ilev, ibase, energy, p, vnl, twoj = [], [], [], [], [], []
        ncomplex, sname, name = [], [], []

        while idx < len(lines):
            line = lines[idx]
            if not line.strip():  # if empty
                idx += 1
                break
            a = line.split()
            ilev.append(int(a[0]))
            ibase.append(int(a[1]))
            energy.append(float(a[2]))
            p.append(int(a[3]))
            vnl.append(int(a[4]))
            twoj.append(float(a[5]))
            ncomplex.append(a[6])
            sname.append(a[7])
            name.append(a[8])
            idx += 1

        block['ILEV'] = np.array(ilev, dtype=int)
        block['IBASE'] = np.array(ibase, dtype=int)
        block['ENERGY'] = np.array(energy, dtype=float)
        block['P'] = np.array(p, dtype=int)
        block['VNL'] = np.array(vnl, dtype=int)
        block['2J'] = np.array(twoj, dtype=float)
        block['ncomplex'] = np.array(ncomplex, dtype='U32')
        block['sname'] = np.array(sname, dtype='U48')
        block['name'] = np.array(name, dtype='U128')
        blocks.append(block)

    return header, tuple(blocks)


def read_en(filename):
    return read_lev(filename)

def read_enf(filename):
    """ read en file with B&E. """
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        nlev, idx = _read_value(lines, idx, int)
        block['EFIELD'], idx = _read_value(lines, idx, float)
        block['BFIELD'], idx = _read_value(lines, idx, float)
        block['FANGLE'], idx = _read_value(lines, idx, float)
        idx += 1

        ilev, energy, pbasis, mbasis = [], [], [], []
        while idx < len(lines):
            line = lines[idx]
            if not line.strip():
                idx += 1
                break
            a = line.split()
            ilev.append(int(a[0]))
            energy.append(float(a[1]))
            pbasis.append(int(a[2]))
            mbasis.append(int(a[3]))
            idx += 1

        block['ilev'] = np.array(ilev, dtype=int)
        block['energy'] = np.array(energy, dtype=float)
        block['pbasis'] = np.array(pbasis, dtype=int)
        block['mbasis'] = np.array(mbasis, dtype=int)
        blocks.append(block)
    return header, tuple(blocks)


def read_trf(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['MULTIP'], idx = _read_value(lines, idx, int)
        block['GAUGE'], idx = _read_value(lines, idx, int)
        block['MODE'], idx = _read_value(lines, idx, int)
        block['EFIELD'], idx = _read_value(lines, idx, float)
        block['BFIELD'], idx = _read_value(lines, idx, float)
        block['FANGLE'], idx = _read_value(lines, idx, float)

        nm = 2 * abs(block['MULTIP']) + 1
        upper_idx, lower_idx = [], []
        upper_pb, lower_pb = [], []
        upper_mb, lower_mb = [], []
        energy, rate = [], []
        mrate_list = []

        j = 0
        current_mrate_row = [0.0] * nm
        im_count = 0

        while idx < len(lines):
            line = lines[idx]
            if not line.strip():
                idx += 1
                break
            im = im_count % nm
            current_mrate_row[im] = float(line[66:80])
            if im == nm - 1:
                upper_idx.append(int(line[:6]))
                upper_pb.append(int(line[6:13]))
                upper_mb.append(int(line[13:17]))
                lower_idx.append(int(line[17:24]))
                lower_pb.append(int(line[24:31]))
                lower_mb.append(int(line[31:35]))
                energy.append(float(line[38:52]))
                rate.append(float(line[94:108]))
                mrate_list.append(current_mrate_row.copy())
                current_mrate_row = [0.0] * nm
                j += 1
            im_count += 1
            idx += 1
        block['upper_index'] = np.array(upper_idx, dtype=int)
        block['lower_index'] = np.array(lower_idx, dtype=int)
        block['upper_pbasis'] = np.array(upper_pb, dtype=int)
        block['lower_pbasis'] = np.array(lower_pb, dtype=int)
        block['upper_mbasis'] = np.array(upper_mb, dtype=int)
        block['lower_mbasis'] = np.array(lower_mb, dtype=int)
        block['energy'] = np.array(energy, dtype=float)
        block['rate'] = np.array(rate, dtype=float)
        block['mrate'] = np.array(mrate_list, dtype=float)
        blocks.append(block)
    return header, tuple(blocks)


def read_tr(filename):
    """ read *a.tr file. """
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['MULTIP'], idx = _read_value(lines, idx, int)
        block['GAUGE'], idx = _read_value(lines, idx, int)
        block['MODE'], idx = _read_value(lines, idx, int)
        uta = header['uta']
        if idx < len(lines) and lines[idx].strip():
            a_check = lines[idx].split()
            if len(a_check) == 10:
                uta = 1
            else:
                uta = 0
        block['uta'] = uta

        lower_idx, lower_2j = [], []
        upper_idx, upper_2j = [], []
        delta_e, gf, rate, multipole = [], [], [], []
        sdev, rci = [], []

        while idx < len(lines):
            line = lines[idx]
            if not line.strip():
                idx += 1
                break
            a = line.split()
            upper_idx.append(int(a[0]))
            upper_2j.append(float(a[1]))
            lower_idx.append(int(a[2]))
            lower_2j.append(float(a[3]))
            delta_e.append(float(a[4]))
            if uta > 0:
                sdev.append(float(a[5]))
                gf.append(float(a[6]))
                rate.append(float(a[7]))
                multipole.append(float(a[8]))
                rci.append(float(a[9]))
            else:
                gf.append(float(a[5]))
                rate.append(float(a[6]))
                multipole.append(float(a[7]))
            idx += 1

        block['lower_index'] = np.array(lower_idx, dtype=int)
        block['lower_2J'] = np.array(lower_2j, dtype=float)
        block['upper_index'] = np.array(upper_idx, dtype=int)
        block['upper_2J'] = np.array(upper_2j, dtype=float)
        block['Delta E'] = np.array(delta_e, dtype=float)
        block['gf'] = np.array(gf, dtype=float)
        block['rate'] = np.array(rate, dtype=float)
        block['multipole'] = np.array(multipole, dtype=float)
        if uta > 0:
            block['sdev'] = np.array(sdev, dtype=float)
            block['rci'] = np.array(rci, dtype=float)
        blocks.append(block)
    return header, tuple(blocks)


def read_ai(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['EMIN'], idx = _read_value(lines, idx, float)
        negrid, idx = _read_value(lines, idx, int)
        block['EGRID'] = np.array([float(lines[i]) for i in range(idx, idx + negrid)], dtype=float)
        idx += negrid

        bound_idx, bound_2j, free_idx, free_2j = [], [], [], []
        delta_e, ai_rate, dc_strength = [], [], []

        while idx < len(lines):
            line = lines[idx]
            if not line.strip():
                idx += 1
                break
            a = line.split()
            bound_idx.append(int(a[0]))
            bound_2j.append(float(a[1]))
            free_idx.append(int(a[2]))
            free_2j.append(float(a[3]))
            delta_e.append(float(a[4]))
            ai_rate.append(float(a[5]))
            dc_strength.append(float(a[6]))
            idx += 1

        block['bound_index'] = np.array(bound_idx, dtype=int)
        block['bound_2J'] = np.array(bound_2j, dtype=float)
        block['free_index'] = np.array(free_idx, dtype=int)
        block['free_2J'] = np.array(free_2j, dtype=float)
        block['Delta E'] = np.array(delta_e, dtype=float)
        block['AI rate'] = np.array(ai_rate, dtype=float)
        block['DC strength'] = np.array(dc_strength, dtype=float)
        blocks.append(block)
    return header, tuple(blocks)


def read_ce(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['QKMODE'], idx = _read_value(lines, idx, int)
        nparams, idx = _read_value(lines, idx, int)
        block['MSUB'], idx = _read_value(lines, idx, int)
        block['PWTYPE'], idx = _read_value(lines, idx, int)
        ntegrid, idx = _read_value(lines, idx, int)
        block['TEGRID'] = np.array([float(lines[i]) for i in range(idx, idx + ntegrid)], dtype=float)
        idx += ntegrid
        block['TE0'], idx = _read_value(lines, idx, float)
        block['ETYPE'], idx = _read_value(lines, idx, int)
        negrid, idx = _read_value(lines, idx, int)
        block['EGRID'] = np.array([float(lines[i]) for i in range(idx, idx + negrid)], dtype=float)
        idx += negrid
        block['UTYPE'], idx = _read_value(lines, idx, int)
        nusr, idx = _read_value(lines, idx, int)
        block['USR'] = np.array([float(lines[i]) for i in range(idx, idx + nusr)], dtype=float)
        idx += nusr
        lower_idx, lower_2j, upper_idx, upper_2j = [], [], [], []
        delta_e, bethe = [], []
        born_0, born_1 = [], []

        collision_str_all = [] 
        crosssection_all = []
        ratio_cs = []

        params_all = [] if block['QKMODE'] == 2 else None

        for tr in range(ntrans):
            a = lines[idx].split()
            idx += 1
            lower_idx.append(int(a[0]))
            lower_2j.append(float(a[1]))
            upper_idx.append(int(a[2]))
            upper_2j.append(float(a[3]))
            delta_e.append(float(a[4]))
            nsub = int(a[5])

            a_bethe = lines[idx].split()
            idx += 1
            bethe.append(float(a_bethe[0]))
            born_0.append(float(a_bethe[1]))
            born_1.append(float(a_bethe[2]))

            if block['QKMODE'] == 2:
                params_all.append([float(l) for l in lines[idx].split()])
                idx += 1

            if block['MSUB']:
                tr_ratio_cs = []
                tr_cs = []
                tr_xs = []
                for sub in range(nsub):
                    tr_ratio_cs.append(float(lines[idx].strip()))
                    idx += 1
                    sub_cs = []
                    sub_xs = []
                    for i in range(nusr):
                        a_sub = lines[idx].split()
                        idx += 1
                        sub_cs.append(float(a_sub[1]))
                        sub_xs.append(float(a_sub[2]))
                    tr_cs.append(sub_cs)
                    tr_xs.append(sub_xs)
                    if sub < nsub - 1:
                        idx += 1
                collision_str_all.append(np.array(tr_cs,dtype=float).T)
                crosssection_all.append(np.array(tr_xs,dtype=float).T)
                ratio_cs.append(np.array(tr_ratio_cs,dtype=float).T)
            else:
                tr_cs = []
                tr_xs = []
                for i in range(nusr):
                    a_sub = lines[idx].split()
                    idx += 1
                    tr_cs.append(float(a_sub[1]))
                    tr_xs.append(float(a_sub[2]))
                collision_str_all.append(tr_cs)
                crosssection_all.append(tr_xs)

        block['lower_index'] = np.array(lower_idx, dtype=int)
        block['lower_2J'] = np.array(lower_2j, dtype=float)
        block['upper_index'] = np.array(upper_idx, dtype=int)
        block['upper_2J'] = np.array(upper_2j, dtype=float)
        block['Delta E'] = np.array(delta_e, dtype=float)
        block['bethe'] = np.array(bethe, dtype=float)
        block['born'] = np.column_stack((born_0, born_1))

        if block['MSUB']:
            block['collision strength'] = collision_str_all
            block['crosssection'] = crosssection_all
            block['ratio collision strength'] = ratio_cs            
        else:
            block['collision strength'] = np.array(collision_str_all, dtype=float)
            block['crosssection'] = np.array(crosssection_all, dtype=float)

        if block['QKMODE'] == 2:
            block['params'] = np.array(params_all, dtype=float)

        blocks.append(block)
    return header, tuple(blocks)



def read_ci(filename):
    """ read *a.ci file. """
    with open(filename, 'r') as f:
        lines = f.readlines()

    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1

    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['QKMODE'], idx = _read_value(lines, idx, int)
        nparams, idx = _read_value(lines, idx, int)
        block['PWTYPE'], idx = _read_value(lines, idx, int)
        ntegrid, idx = _read_value(lines, idx, int)
        block['TEGRID'] = np.array([float(lines[i]) for i in range(idx, idx + ntegrid)], dtype=float)
        idx += ntegrid
        block['ETYPE'], idx = _read_value(lines, idx, int)
        negrid, idx = _read_value(lines, idx, int)
        block['EGRID'] = np.array([float(lines[i]) for i in range(idx, idx + negrid)], dtype=float)
        idx += negrid
        block['UTYPE'], idx = _read_value(lines, idx, int)
        nusr, idx = _read_value(lines, idx, int)
        block['USR'] = np.array([float(lines[i]) for i in range(idx, idx + nusr)], dtype=float)
        idx += nusr

        bound_idx, bound_2j, free_idx, free_2j = [], [], [], []
        delta_e, delta_l = [], []
        parameters_list = []
        collision_str_list = []
        crosssection_list = []

        for tr in range(ntrans):
            a = lines[idx].split()
            idx += 1
            bound_idx.append(int(a[0]))
            bound_2j.append(float(a[1]))
            free_idx.append(int(a[2]))
            free_2j.append(float(a[3]))
            delta_e.append(float(a[4]))
            delta_l.append(int(a[5]))
            param_line = lines[idx].split()
            idx += 1
            parameters_list.append([float(l) for l in param_line[:nparams]])
            cs_row = []
            xs_row = []
            for i in range(nusr):
                a_sub = lines[idx].split()
                idx += 1
                # a_sub[0] is the collision energy (egrid)
                cs_row.append(float(a_sub[1]))
                xs_row.append(float(a_sub[2]))
            collision_str_list.append(cs_row)
            crosssection_list.append(xs_row)

        block['bound_index'] = np.array(bound_idx, dtype=int)
        block['bound_2J'] = np.array(bound_2j, dtype=float)
        block['free_index'] = np.array(free_idx, dtype=int)
        block['free_2J'] = np.array(free_2j, dtype=float)
        block['Delta E'] = np.array(delta_e, dtype=float)
        block['Delta L'] = np.array(delta_l, dtype=int)
        block['parameters'] = np.array(parameters_list, dtype=float)
        block['collision strength'] = np.array(collision_str_list, dtype=float)
        block['crosssection'] = np.array(crosssection_list, dtype=float)

        blocks.append(block)

    return header, tuple(blocks)

def read_ri(df):
    r = {}
    with open(df, 'r') as f:
        for x in f:
            x = x.split()
            if len(x) < 3:
                continue
            if x[0] == 'zbar':
                r['te'] = float(x[2])
                r['ne'] = float(x[3])
                r['nt'] = float(x[4])
                r['zb'] = float(x[5])
                r['za'] = int(x[6])
                r['k0'] = int(x[7])
                r['k1'] = int(x[8])
            elif x[0] == 'nele':
                r['ks'] = np.array([int(a) for a in x[1:]])
            elif x[0] == 'ni':
                n = int(x[1])
                if n == 0:
                    r['tni'] = np.array([float(a) for a in x[2:]])
                    r['nx'] = [0]
                    r['nni'] = [r['tni']]
                else:
                    r['nx'].append(int(x[1]))
                    r['nni'].append(np.array([float(a) for a in x[2:]]))
            else:
                n0 = int(x[1])
                n1 = int(x[2])
                if n0 == 0 and n1 == 0:
                    r['t'+x[0]] = np.array([0.0]+[float(a) for a in x[3:]])
                    r['n'+x[0]] = [r['t'+x[0]]]
                else:
                    r['n'+x[0]].append(np.array([0.0]+[float(a) for a in x[3:]]))
                    
    for k in r.keys():
        v = r[k]
        if type(v)==type([]):
            r[k] = np.array(v)
    nn = len(r['nx'])
    nk = len(r['ks'])
    for k in r.keys():
        v = r[k]
        if type(v) == np.ndarray:
            s = v.shape
            if len(s) == 2 and s[0] == nn*nn:
                r[k] = v.reshape((nn,nn,nk))
    nni = np.zeros((nn,nk))
    nni[:,-1] = 1.0
    nzb = np.zeros(nn)
    for i in range(nk-1,1,-1):
        ri = np.cumsum(r['nrion'][0,1:,i])
        rr = np.cumsum(r['nrrec'][0,1:,i])
        w = np.where(rr > 0)[0]
        if len(w) > 0:
            w1 = w+1
            i1 = i-1
            nni[w1,i1] = nni[w1,i]*ri[w]/rr[w]
    for i in range(1,nn):
        nni[i] = nni[i]/np.sum(nni[i])
        nzb[i] = np.sum(nni[i]*(r['za']-r['ks']))
    r['nnp'] = nni
    r['nzb'] = nzb
    if nn > 4:
        nzk = (nzb[-1]-nzb[-3])/(r['nx'][-1]-r['nx'][-3])
        ipd = jsp(r['ne']/1e24, r['te'], r['zb'], r['zb'])
        nmx = (int)(sqrt(r['zb']**2*const.Ryd_eV/ipd))
        xzb = nzb[-1] + (nmx-r['nx'][-1])*nzk
        r['nmx'] = nmx
        r['nzk'] = nzk
        r['xzb'] = xzb
    
    return r

def read_rr(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['QKMODE'], idx = _read_value(lines, idx, int)
        block['MULTIP'], idx = _read_value(lines, idx, int)
        nparams, idx = _read_value(lines, idx, int)

        ntegrid, idx = _read_value(lines, idx, int)
        block['TEGRID'] = np.array([float(lines[i]) for i in range(idx, idx + ntegrid)], dtype=float)
        idx += ntegrid

        block['ETYPE'], idx = _read_value(lines, idx, int)
        negrid, idx = _read_value(lines, idx, int)
        block['EGRID'] = np.array([float(lines[i]) for i in range(idx, idx + negrid)], dtype=float)
        idx += negrid

        block['UTYPE'], idx = _read_value(lines, idx, int)
        nusr, idx = _read_value(lines, idx, int)
        block['USR'] = np.array([float(lines[i]) for i in range(idx, idx + nusr)], dtype=float)
        idx += nusr

        bound_idx, bound_2j, free_idx, free_2j = [], [], [], []
        delta_e, delta_l = [], []
        parameters_list = []
        rr_cs_list = []
        pi_cs_list = []
        gf_list = []

        for tr in range(ntrans):
            a = lines[idx].split()
            idx += 1
            bound_idx.append(int(a[0]))
            bound_2j.append(float(a[1]))
            free_idx.append(int(a[2]))
            free_2j.append(float(a[3]))
            delta_e.append(float(a[4]))
            delta_l.append(int(a[5]))

            if block['QKMODE'] == 2:  # FIT mode
                parameters_list.append([float(l) for l in lines[idx].split()])
                idx += 1
            else:
                # non-FIT mode
                parameters_list.append([])

            tr_rr = []
            tr_pi = []
            tr_gf = []
            for i in range(nusr):
                a_sub = lines[idx].split()
                idx += 1
                tr_rr.append(float(a_sub[1]))
                tr_pi.append(float(a_sub[2]))
                tr_gf.append(float(a_sub[3]))

            rr_cs_list.append(tr_rr)
            pi_cs_list.append(tr_pi)
            gf_list.append(tr_gf)

        block['bound_index'] = np.array(bound_idx, dtype=int)
        block['bound_2J'] = np.array(bound_2j, dtype=float)
        block['free_index'] = np.array(free_idx, dtype=int)
        block['free_2J'] = np.array(free_2j, dtype=float)
        block['Delta E'] = np.array(delta_e, dtype=float)
        block['Delta L'] = np.array(delta_l, dtype=int)
        block['parameters'] = np.array(parameters_list, dtype=float)
        block['RR crosssection'] = np.array(rr_cs_list, dtype=float)
        block['PI crosssection'] = np.array(pi_cs_list, dtype=float)
        block['gf'] = np.array(gf_list, dtype=float)
        blocks.append(block)
    return header, tuple(blocks)


def read_sp(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        block['NELE'], idx = _read_value(lines, idx, int)
        ntrans, idx = _read_value(lines, idx, int)
        block['TYPE'], idx = _read_value(lines, idx, str)
        block['IBLK'], idx = _read_value(lines, idx, int)
        block['ICOMP'], idx = _read_value(lines, idx, str)
        block['FBLK'], idx = _read_value(lines, idx, int)
        block['FCOMP'], idx = _read_value(lines, idx, str)

        blk, level = [], []
        abs_energy, population = [], []
        delta_e, emissivity = [], []

        for tr in range(ntrans):
            a = lines[idx].split()
            idx += 1
            blk.append(int(a[0]))
            level.append(int(a[1]))
            abs_energy.append(float(a[2]))
            population.append(float(a[3]))
            delta_e.append(float(a[4]))
            emissivity.append(float(a[5]))

        block['block'] = np.array(blk, dtype=int)
        block['level'] = np.array(level, dtype=int)
        block['abs. energy'] = np.array(abs_energy, dtype=float)
        block['population'] = np.array(population, dtype=float)
        block['Delta E'] = np.array(delta_e, dtype=float)
        block['emissivity'] = np.array(emissivity, dtype=float)
        blocks.append(block)
    return header, tuple(blocks)


def read_wfun(fn, npi=0, rmax=None):
    r = np.loadtxt(fn, unpack=1)
    d = np.loadtxt(fn, max_rows=25, comments='@',
                   usecols=0, delimiter='=', dtype=str)
    h = np.loadtxt(fn, max_rows=25, comments='@', delimiter='=', usecols=1)
    n = 0
    k = 0
    e = 0.0
    ze = 0.0
    for i in range(25):
        a = d[i][1:].strip()
        if a == 'n':
            n = int(h[i])
        elif a == 'kappa':
            k = int(h[i])
        elif a == 'energy':
            e = float(h[i])
        elif a == 'zenergy':
            ze = float(h[i])
        elif a == 'ilast':
            break
    i = int(h[i])+1
    r0 = r[1][:i]
    p0 = r[4][:i]
    q0 = r[5][:i]
    pa = ()
    if n == 0:
        pa = (r[1][i:],r[3][i:],r[2][i:])
        if npi == 0:
            re = r[1][i:]
            te = r[3][i:]
            ae0 = r[2][i:]
            ae1 = r[4][i:]
            ae2 = r[5][i:]
        else:
            a0 = list(r[2][i:])
            t0 = list(r[3][i:])
            a1 = list(r[4][i:])
            a2 = list(r[5][i:])
            r1 = list(r[1][i:])
            ts = []
            nr = len(r1)
            tnr = 0
            for i in range(1,nr):
                dt = t0[i]-t0[i-1]
                nt = int(2+dt/(np.pi/npi))
                ts.append(np.linspace(t0[i-1],t0[i],nt)[:-1])
                tnr += nt-1
                if not rmax is None:
                    if (r1[i] >= rmax):
                        break
            re = np.zeros(tnr)
            te = np.zeros(tnr)
            ae0 = np.zeros(tnr)
            ae1 = np.zeros(tnr)
            ae2 = np.zeros(tnr)
            i0 = 0
            for x in ts:
                x = list(x)
                i1 = i0 + len(x)
                te[i0:i1] = x
                re[i0:i1] = util.UVIP3P(t0, r1, x)
                ae0[i0:i1] = util.UVIP3P(t0, a0, x)
                ae1[i0:i1] = util.UVIP3P(t0, a1, x)
                ae2[i0:i1] = util.UVIP3P(t0, a2, x)
                i0 = i1
        r0 = np.append(r0, re)
        p0 = np.append(p0, ae0*np.sin(te))
        q0 = np.append(q0, ae1*np.cos(te)+ae2*np.sin(te))
    return n,k,e,ze,r0,p0,q0,pa,r

def read_den(fn, cfg=1, rnd=4):
    if cfg == 0:
        return np.loadtxt(fn, unpack=1)
    eps = 10**(-rnd)
    with open(fn, 'r') as f:
        rs = f.readlines(1000)
        nlq = []
        nq = 0.0
        for i in range(1,len(rs)):
            if len(rs[i]) < 1:
                continue
            if rs[i][0] != '#':
                break
            a = rs[i][1:].split()
            n = float(a[1])
            ka = int(a[2])
            e = float(a[3])
            if ka < 0:
                k = -ka-1
                if cfg > 1 or e < 0:
                    nq = nq + float(a[4])
                    nlq.append((n,k,round(nq,rnd)))
                nq = 0.0
            else:
                k = ka
                if cfg > 1 or e < 0:
                    nq = float(a[4])
                else:
                    nq = 0.0
    return cfgnr(nlq)

def rbp(fn):
    r = {}
    with open(fn, 'rb') as f:
        r['mode'] = struct.unpack('i', f.read(4))[0]
        r['flag'] = struct.unpack('i', f.read(4))[0]
        r['rcore'] = struct.unpack('i', f.read(4))[0]
        r['nmax'] = struct.unpack('i', f.read(4))[0]
        r['maxrp'] = struct.unpack('i', f.read(4))[0]
        r['hxs'] = struct.unpack('d', f.read(8))[0]
        r['ahx'] = struct.unpack('d', f.read(8))[0]
        r['ihx'] = struct.unpack('d', f.read(8))[0]
        r['rhx'] = struct.unpack('d', f.read(8))[0]
        r['dhx'] = struct.unpack('d', f.read(8))[0]
        r['bhx'] = struct.unpack('d', f.read(8))[0]
        r['chx'] = struct.unpack('d', f.read(8))[0]
        r['hx0'] = struct.unpack('d', f.read(8))[0]
        r['hx1'] = struct.unpack('d', f.read(8))[0]
        r['ratio'] = struct.unpack('d', f.read(8))[0]
        r['asymp'] = struct.unpack('d', f.read(8))[0]
        r['rmin'] = struct.unpack('d', f.read(8))[0]
        r['N'] = struct.unpack('d', f.read(8))[0]
        r['N1'] = struct.unpack('d', f.read(8))[0]
        r['lambda'] = struct.unpack('d', f.read(8))[0]
        r['a'] = struct.unpack('d', f.read(8))[0]
        r['ar'] = struct.unpack('d', f.read(8))[0]
        r['br'] = struct.unpack('d', f.read(8))[0]
        r['ib'] = struct.unpack('i', f.read(4))[0]
        r['ib0'] = struct.unpack('i', f.read(4))[0]
        r['nb'] = struct.unpack('i', f.read(4))[0]
        r['ib1'] = struct.unpack('i', f.read(4))[0]
        r['bqp'] = struct.unpack('d', f.read(8))[0]
        r['rb'] = struct.unpack('d', f.read(8))[0]
        r['mps'] = struct.unpack('i', f.read(4))[0]
        r['zps'] = struct.unpack('d', f.read(8))[0]
        r['nps'] = struct.unpack('d', f.read(8))[0]
        r['tps'] = struct.unpack('d', f.read(8))[0]
        r['rps'] = struct.unpack('d', f.read(8))[0]
        r['dps'] = struct.unpack('d', f.read(8))[0]
        r['aps'] = struct.unpack('d', f.read(8))[0]
        r['bps'] = struct.unpack('d', f.read(8))[0]
        r['nbt'] = struct.unpack('d', f.read(8))[0]
        r['nbs'] = struct.unpack('d', f.read(8))[0]
        r['nqf'] = struct.unpack('d', f.read(8))[0]
        r['efm'] = struct.unpack('d', f.read(8))[0]
        r['eth'] = struct.unpack('d', f.read(8))[0]
        r['ewd'] = struct.unpack('d', f.read(8))[0]
        r['fps'] = struct.unpack('d', f.read(8))[0]
        r['ups'] = struct.unpack('d', f.read(8))[0]
        r['xps'] = struct.unpack('d', f.read(8))[0]
        r['jps'] = struct.unpack('d', f.read(8))[0]
        r['ips'] = struct.unpack('i', f.read(4))[0]
        r['sturm'] = struct.unpack('d', f.read(8))[0]
        r['nws'] = r['maxrp']*(36+3*consts.NKSEP+3*consts.NKSEP1)
        r['dws'] = np.frombuffer(f.read(8*r['nws']), dtype=float)
        kc = []
        ec = []
        while(True):
            b = f.read(4+4+8+8)
            if len(b) != 24:
                break
            i0,i1,d0,d1 = struct.unpack('iidd', b)
            kc.append((i0,i1))
            ec.append((d0,d1))
        r['kc'] = np.array(kc)
        r['ec'] = np.array(ec)
    return r

def read_pot(fn, cfg=None, header=None, rnd=4):
    if cfg is None and header is None:
        return np.loadtxt(fn, unpack=1)
    nw = 0
    nc = 0
    with open(fn, 'r') as f:
        rs = f.readlines(30000)
        for i in range(len(rs)):
            if (len(rs[i]) > 7 and rs[i][:7] == '#    0 '):
                nw = i
                nc = 1
                break
            if (len(rs[i]) < 7):
                break
        for i in range(nw+1,len(rs)):
            if len(rs[i]) < 7:
                break
            nc = nc+1
    if not header is None:
        rs = np.loadtxt(fn, unpack=1, max_rows=nw, comments='@',
                        usecols=1, dtype=str)
        rd = np.loadtxt(fn, unpack=1, max_rows=nw, comments='@', usecols=3)
        r = {}
        for i in range(len(rs)):
            r[rs[i]] = rd[i]
        if len(header) == 0:
            return r
        return r[header]
    d = np.loadtxt(fn, unpack=1, comments='@', skiprows=nw,
                   max_rows=nc, usecols=range(1,10))
    if cfg is None:
        return d
    if cfg == 'bnd' or cfg == 1 or cfg == 'ac' or cfg == 2:
        ns = np.int32(d[1])
        ks = np.int32(d[2])
        #print(ns)
        #print(ks)
        nlq = []
        eps = 10**(-rnd)
        for n in range(min(ns),max(ns)+1):
            for k in range(n):
                w = np.where((ns==n)&((ks==k)|(ks==-(k+1))))[0]
                if len(w) == 0:
                    continue
                e = np.mean(d[-1][w])
                if (cfg == 'bnd' or cfg == 1) and e >= 0:
                    continue
                if cfg == 2:
                    nq = np.sum(d[3][w])
                else:                    
                    nq = np.sum(d[3][w])
                if nq >= eps:
                    if cfg == 'bnd' or cfg > 0:                    
                        nlq.append((n,k,round(nq,rnd)))
                    else:
                        nlq.append((n,k,nq,e*const.Hartree_eV))
        if cfg == 'bnd' or cfg == 1 or cfg == 2:
            return cfgnr(nlq)
        else:            
            return nlq
    if (cfg[-1] == '+'):
        j = 1
    elif (cfg[-1] == '-'):
        j = -1
    else:
        j = 0
    if j == 0:
        k = fac.SPECSYMBOL.index(cfg[-1:])
        n = int(cfg[:-1])
    else:
        k = fac.SPECSYMBOL.index(cfg[-2:-1])
        n = int(cfg[:-2])
    dn = np.int32(d[1])
    dk = np.int32(d[2])
        
    w1 = np.where((dn == n) & (dk == k))[0]
    w2 = np.where((dn == n) & (dk == -(k+1)))[0]

    if j == 0:
        fb = np.sum(d[3][w1])+np.sum(d[3][w2])
        eb = np.sum(d[8][w1]*abs(d[2][w1]))+np.sum(d[8][w2]*abs(d[2][w2]))
        eb = eb / (np.sum(abs(d[2][w1]))+np.sum(abs(d[2][w2])))
        eb = eb * const.Hartree_eV
    elif j == 1:
        fb = np.sum(d[3][w2])        
        eb = np.sum(d[8][w2])/len(w2) * const.Hartree_eV
    else:
        fb = np.sum(d[3][w1])
        eb = np.sum(d[8][w1])/len(w1) * const.Hartree_eV
    return fb,eb
        
def valence_shells(fn, nr=0):
    z = read_pot(fn, header='Z')
    r = read_pot(fn, cfg='')
    i = r[-1].argmax()
    r[-1] = r[-1]
    z1 = 1+(z-r[4][-1])
    de1 = ((z1+1)**2-z1**2)/(2*r[1][-1]**2)
    z1 = 1+(z-r[4])
    de0 = ((z1+1)**2-(z1**2))/(2*r[1]**2)
    de = de0-de1
    ei = -r[-1][i]
    ex = r[-1][i]-r[-1]+de
    w = np.where(ex < ei)[0]
    x = []
    nm = int(r[1].max())
    f = np.zeros((nm,nm),dtype=np.int32)
    for i in w:
        if nr == 0:
            x.append((int(r[1][i]),int(r[2][i])))
        else:
            k,j = k2lj(int(r[2][i]))
            if f[int(r[1][i])-1,k] == 0:
                x.append((int(r[1][i]),k))
                f[int(r[1][i])-1,k] = 1
    return x
    
def read_rra(fn):
    """ read the output of the Asymmetry function """
    r = {}
    with open(fn, 'r') as f:
        lines = f.readlines()
    if len(lines) < 3:
        return r

    a = ''
    for i in range(len(lines)):
        x = lines[i]
        if len(x) < 2:
            continue
        x = x.split()
        if (x[0] == '#'):
            if a == '':
                a = x[1]
            else:
                if len(x) == 8 or len(x) == 9:
                    s = x[1]
                    nt = int(x[6])
                    nq = int(x[-1])
                else:
                    s = x[1]+'_'+x[2]
                    nt = int(x[4])
                    nq = int(x[-1])
                if len(x) == 6 or len(x) == 8:
                    if (nq > 1000):
                        nq = nq%1000
                if (1 == nq%2):
                    nq = nq+1
                nq = nq+1
                sk = a+':'+s
                a = ''
                p = 0
                d = np.zeros((nq*2+9,nt))
                r[sk] = d
        else:
            if p < nt:
                for j in range(len(x)):
                    d[j,p] = float(x[j])                
            else:
                k = p%nt
                q = int(p/nt)+8
                d[q,k] = float(x[1])
                d[q+nq,k] = float(x[2])                
            p = p+1
    return r

def interp_rra(d, ea, aa=None):    
    if aa is None:
        x = np.log(ea)
        x0 = np.log(d[0])
        if (len(x0) < 1):
            r = np.zeros((10,1))
            r[:9] = d.copy()
            r[9] = (1-r[6])/(1+r[6])
        else:
            r = np.zeros((10,len(x)))
            r[0] = ea.copy()
            r[1] = r[0]+d[1][0]-d[0][0]
            for i in range(2,9):
                r[i] = np.exp(np.interp(x, x0, np.log(d[i])))
            r[9] = (1-r[6])/(1+r[6])
        return r
    x0 = np.log(d[0])
    nq = int((d.shape[0]-8)/2)
    if len(x0) == 1:
        b = d[9:nq+9,0]
        bp = d[nq+9:,0]
    else:
        x = np.log(ea)
        b = np.zeros(nq)
        bp = np.zeros(nq)
        for q in range(nq):
            b[q] = np.interp(x, x0, d[9+q])
            bp[q] = np.interp(x, x0, d[9+nq+q])
    na =len(aa)
    r = np.zeros((5,na))
    r[0] = aa.copy()
    r[1] = np.cos(r[0]*np.pi/180)
    for i in range(na):
        x = r[1][i]
        x = max(-0.999999,x)
        x = min( 0.999999,x)
        b0 = 0.0
        b1 = 0.0
        for q in range(nq):
            if abs(x) > 0.99999:
                y0 = 1.0
            else:
                y0 = fac.Legendre(abs(x), q, 0)[0]
            if (q%2 == 1 and x < 0):
                y0 = -y0
            b0 = b0 + b[q]*y0
            if q >= 2:
                if abs(x) > 0.99999:
                    y1 = 0.0
                else:
                    y1 = fac.Legendre(abs(x), q, 2)[0]
                if (q%2 == 1 and x < 0):
                    y1 = -y1
                b1 = b1 + bp[q]*y1/(q*(q-1))
        r[2,i] = b0
        r[3,i] = b1
        r[4,i] = -b1/b0
    return r


def read_rt(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    header, idx = _get_header(lines, idx=0)
    if header['NBlocks'] == 0:
        return header, ()
    idx += 1
    blocks = []
    while idx < len(lines):
        if not lines[idx].strip():
            idx += 1
            continue
        block = {}
        ntrans, idx = _read_value(lines, idx, int)
        block['EDEN'], idx = _read_value(lines, idx, float)
        block['EDIST'], idx = _read_value(lines, idx, int)
        npedis, idx = _read_value(lines, idx, int)
        block['EDIS'] = np.array([float(lines[i]) for i in range(idx, idx + npedis)], dtype=float)
        idx += npedis

        block['PDEN'], idx = _read_value(lines, idx, float)
        block['PDIST'], idx = _read_value(lines, idx, int)
        nppdis, idx = _read_value(lines, idx, int)
        block['PPDIS'] = np.array([float(lines[i]) for i in range(idx, idx + nppdis)], dtype=float)
        idx += nppdis

        idx += 1

        blk, level = [], []
        nb, tr, ce, rr, ai, ci = [], [], [], [], [], []
        ncomplex = []

        for tr_idx in range(ntrans):
            line = lines[idx]
            idx += 1
            if not line.strip():
                break
            blk.append(int(line[:6]))
            level.append(int(line[7:11]))
            nb.append(float(line[12:24]))
            tr.append(float(line[25:36]))
            ce.append(float(line[37:48]))
            rr.append(float(line[49:60]))
            ai.append(float(line[61:72]))
            ci.append(float(line[73:84]))
            ncomplex.append(line[85:].strip())

        block['block'] = np.array(blk, dtype=int)
        block['level'] = np.array(level, dtype=int)
        block['NB'] = np.array(nb, dtype=float)
        block['TR'] = np.array(tr, dtype=float)
        block['CE'] = np.array(ce, dtype=float)
        block['RR'] = np.array(rr, dtype=float)
        block['AI'] = np.array(ai, dtype=float)
        block['CI'] = np.array(ci, dtype=float)
        block['ncomplex'] = np.array(ncomplex, dtype='U20')
        blocks.append(block)
    return header, tuple(blocks)

MAX_SYMMETRIES = 256

def read_ham(filename):
    """ Read hamiltonian """
    header = OrderedDict()
    hamiltonian = []
    with open(filename, 'rb') as f:
        header['ng0'] = struct.unpack('i', f.read(4))[0]
        header['ng'] = struct.unpack('i', f.read(4))[0]
        header['kg'] = [struct.unpack('i', f.read(4))[0] 
                        for i in range(header['ng'])]
        header['ngp'] = struct.unpack('i', f.read(4))[0]
        header['kgp'] = [struct.unpack('i', f.read(4))[0]
                         for i in range(header['ngp'])]
            
        for s in range(MAX_SYMMETRIES):
            h = OrderedDict()
            hamiltonian.append(h)  # store the reference first
            
            h['s'] = struct.unpack('i', f.read(4))[0]
            h['dim'] = struct.unpack('i', f.read(4))[0]
            if h['dim'] <= 0:
                continue
            
            h['orig_dim'] = struct.unpack('i', f.read(4))[0]
            h['n_basis'] = struct.unpack('i', f.read(4))[0]
            h['basis'] = [struct.unpack('i', f.read(4))[0]
                             for i in range(h['n_basis'])]
            # number of elements
            n = struct.unpack('i', f.read(4))[0]
            
            h['i'] = np.zeros(n, int)
            h['j'] = np.zeros(n, int)
            h['value'] = np.zeros(n, float)
            for i in range(n):
                h['i'][i] = struct.unpack('i', f.read(4))[0]
                h['j'][i] = struct.unpack('i', f.read(4))[0]
                h['value'][i] = struct.unpack('d', f.read(8))[0]

    return header, hamiltonian
    
def comments(fn, hint=2048):
    with open(fn, 'r') as f:
        r = f.readlines(hint)
        r = [x[:2] for x in r]
        for i in range(len(r)):
            if r[i][0] == ' ' or r[i][0].isdigit():
                break
        return r[:i]

def valid_lines(fn):
    with open(fn) as f:
        for i,line in enumerate(f):
            line = line.lstrip()
            if len(line) > 20 and not line[0].isalpha():
                yield line

def mix_header_lines(fn):
    mh = '============Mixing Coefficients==================='
    n = len(mh)
    nh = 0
    with open(fn) as f:
        for i,line in enumerate(f):
            nh += 1
            if line[:n] == mh:
                break
    return nh

def read_bst(fn):
    nh = mix_header_lines(fn)
    h0 = np.loadtxt(fn, skiprows=1, max_rows=nh-3, unpack=1,
                    usecols=range(7), dtype=int)
    h1 = np.loadtxt(fn, skiprows=1, max_rows=nh-3, unpack=1,
                    usecols=(7,8,9), dtype=str)
    return h0,h1

def read_mix(fn):
    nh = mix_header_lines(fn)
    r = np.loadtxt(fn, unpack=1, skiprows=nh)
    return r
    
def load_fac(fn):
    r = np.loadtxt(valid_lines(fn), unpack=1, ndmin=2)
    return r

def load_atm(fn):
    ks = {'s':0, 'p':1, 'd':2, 'f':3, 'g':4, 'h':5, 'i':6, 'k':7, 'l':8, 'm':9}
    with open(fn) as f:
        zi = 0
        nx = 0
        t = -2
        q = 0
        s0 = ' Atomic Number ='
        n0 = len(s0)
        s1 = ' Total Number of Energy'
        n1 = len(s1)
        s2 = '------------------------------'
        n2 = len(s2)
        ix = -1
        for x in f:
            ix = ix+1
            if len(x) < 6:
                continue
            if len(x) > n0 and x[:n0] == s0:
                zi = int(x.split('=')[-1])
            elif len(x) > n1 and x[:n1] == s1:
                nx = int(x.split('=')[-1])
            elif t < 0 and len(x) > n2 and x[:n2] == s2:
                if t == -1:
                    ilev = np.zeros(nx, dtype=np.int32)
                    e = np.zeros(nx)
                    j = ilev.copy()
                    wj = j.copy()
                    z = j.copy()
                    k = j.copy()
                    p = j.copy()
                    s = np.chararray(nx, itemsize=128)
                    tm = s.copy()
                    cn = s.copy()
                    iup = j.copy()
                    ilo = j.copy()
                    te = e.copy()
                    tf = e.copy()
                    tt = j.copy()
                    ti = j.copy()
                t = t + 1
            elif nx > 0 and t >= 0:
                if t >= nx:
                    break
                x = x.strip().split()
                if len(x) < 6:
                    continue
                if x[0].strip() == 'Index':
                    continue
                ilev[t] = int(x[0])
                z[t] = zi
                k[t] = int(x[1])
                e[t] = float(x[5])
                if len(x) == 6:
                    x.append('.0')
                elif len(x) == 7:
                    x.append('1s(0)')
                elif len(x) == 9:
                    x[6] = x[6]+' '+x[7]
                    x[7] = x[8]
                a = x[6].split('.')
                if len(a) > 1:
                    j[t] = int(a[1])
                else:
                    a = x[6].split('[')
                    j[t] = -1
                    if len(a) == 2:
                        a = a[1].split(']')
                        if len(a[0]) > 0:
                            a = a[0]
                            if a[-1] == '*':
                                if len(a) > 1:
                                    j[t] = int(a[:-1])
                            else:
                                j[t] = int(a)
                wj[t] = j[t]+1
                a = x[-1].strip()
                cn[t] = a
                tm[t] = x[-1]
                a = a.replace('(','').replace(')','.')
                a = a.strip()
                if (len(a) > 0):
                    a = a[:-1]
                    b = a.split('.')
                    kt = 0
                    a = ''
                    for c in b:
                        if c[0] == '{':
                            c = c[4:]
                        if c[1].isdigit():
                            ic = 2
                        else:
                            ic = 1
                        kt += ks[c[ic:ic+1]]*int(c[ic+1:])
                        a += '.' + c
                    p[t] = kt%2
                    s[t] = a[1:]
                    t += 1
        return ilev[:t],k[:t],e[:t],j[:t],p[:t],s[:t],iup[:q],ilo[:q],ti[:q],tt[:q],te[:q],tf[:q],tm[:t],wj[:t],cn[:t],z[:t]
                
def load_atbase(fn, trans=0):
    ks = {'s':0, 'p':1, 'd':2, 'f':3, 'g':4, 'h':5, 'i':6, 'k':7, 'l':8, 'm':9}
    with open(fn) as f:
        x = f.readline()
        x = f.readline()
        sid = ' The FORMAT ID for this file'
        if len(x) > len(sid) and x[:len(sid)] == sid:
            return load_atm(fn)
        if trans > 0:
            d = f.readlines()
        else:
            d = []
            for x in f:
                if len(x) < 6:
                    continue
                d.append(x)
                if x[2:6] == 'Tran':
                    break
        nx = len(d)
        ilev = np.zeros(nx, dtype=np.int32)
        e = np.zeros(nx)
        j = ilev.copy()
        wj = j.copy()
        z = j.copy()
        k = j.copy()
        p = j.copy()
        s = np.chararray(nx, itemsize=128)
        tm = s.copy()
        cn = s.copy()
        iup = j.copy()
        ilo = j.copy()
        te = e.copy()
        tf = e.copy()
        tt = j.copy()
        ti = j.copy()
        t = 0
        q = -1
        zi = 0
        for i in range(nx):
            x = d[i]
            if len(x) < 6:
                continue
            if x[2:6] == 'Tran':
                q = 0                
            if x[0] == '#':
                if len(x) > 60 and x[31:44] == 'Atomic number':
                    zi = int(x[47:54])
                continue
            if len(x) < 90:
                continue
            x = x.strip().split()
            if q >= 0:
                if trans == 0:
                    break                
                iup[q] = int(x[0])
                ilo[q] = int(x[1])
                ti[q] = int(x[2])
                tt[q] = int(x[3])
                te[q] = float(x[4])
                tf[q] = float(x[5])
                q += 1
                continue
            ilev[t] = int(x[0])
            z[t] = zi
            k[t] = int(x[1])
            e[t] = float(x[2])
            j[t] = int(2*float(x[4]))
            wj[t] = int(float(x[3]))
            if len(x) == 5:
                tm[t] = b'1S'
                a = '1s(0)'
            elif len(x) == 7:
                tm[t] = x[5]
                a = x[6]
            else:
                tm[t] = x[5] + ' ' + x[6]
                a = x[7]
            cn[t] = a
            a = a.replace('(','').replace(')','.')
            a = a.strip()
            if (len(a) > 0):
                a = a[:-1]
                b = a.split('.')
                kt = 0
                a = ''
                for c in b:
                    if c[0] == '{':
                        c = c[4:]
                    ik = 1
                    while c[ik].isdigit():
                        ik += 1                        
                    kt += ks[c[ik]]*int(c[ik+1:])
                    a += '.' + c
                p[t] = kt%2
                s[t] = a[1:]
                t += 1
        return ilev[:t],k[:t],e[:t],j[:t],p[:t],s[:t],iup[:q],ilo[:q],ti[:q],tt[:q],te[:q],tf[:q],tm[:t],wj[:t],cn[:t],z[:t]

def remove_closed(s):
    b = s.split('.')
    a = []
    for x in b:
        if x.rfind(')') < 0:
            a.append(x)
    r = ''
    na = len(a)
    if na == 0:
        return r
    for i in range(na):
        n,l,q = nlq(a[i])
        if (i == na-1 and r == '') or (q > 0 and q < 2*(2*l+1)):
            r = r + '.%d%s%d'%(n,fac.SPECSYMBOL[l],q)
    return r[1:]

class FLEV:
    def sort(self):
        i = np.argsort(self.e)
        self.e = self.e[i]
        self.p = self.p[i]
        self.j = self.j[i]
        self.c = self.c[i]
        self.v = self.v[i]
        self.s = self.s[i]
        self.n = self.n[i]
        self.ig = self.ig[i]
        self.ib = self.ib[i]
        self.ibk = self.ibk[i]

    def add(self, a):
        r = FLEV(None)
        r.concat(self, a)
        return r

    def copy(self):
        r = FLEV(None)
        r.e0 = self.e0
        r.ei = self.ei
        r.e = self.e.copy()
        r.p = self.p.copy()
        r.j = self.j.copy()
        r.c = self.c.copy()
        r.v = self.v.copy()
        r.s = self.s.copy()
        r.n = self.n.copy()
        r.ig = self.ig.copy()
        r.ib = self.ib.copy()
        r.ibk = self.ibk.copy()
        r.nele = self.nele.copy()
        if not self.wj is None:
            r.wj = self.wj.copy()
        else:
            r.wj = r.wj
        if not self.ilev is None:
            r.ilev = self.ilev.copy()
        else:
            r.ilev = None
        r.iu = self.iu.copy()
        return r
    
    def concat(self, g, c):
        ng = len(g.e)
        nc = len(c.e)
        n = ng+nc
        self.e0 = min(g.e0, c.e0)
        self.e = np.zeros(n, dtype=float)
        self.p = np.zeros(n, dtype=int)
        self.j = np.zeros(n, dtype=int)
        self.c = np.chararray(n, itemsize=32)
        self.v = np.chararray(n, itemsize=3)
        self.s = np.chararray(n, itemsize=48)
        self.n = np.chararray(n, itemsize=128)
        self.ig = np.zeros(n, dtype=int)
        self.ib = np.zeros(n, dtype=int)
        self.ibk = np.zeros(n, dtype=int)
        self.iu = np.zeros(n, dtype=int)
        self.e[:ng] = g.e
        self.e[ng:] = c.e
        self.p[:ng] = g.p
        self.p[ng:] = c.p
        self.j[:ng] = g.j
        self.j[ng:] = c.j
        self.c[:ng] = g.c
        self.c[ng:] = c.c
        self.v[:ng] = g.v
        self.v[ng:] = c.v
        self.s[:ng] = g.s
        self.s[ng:] = c.s
        self.n[:ng] = g.n
        self.n[ng:] = c.n
        self.ig[:ng] = g.ig
        self.ig[ng:] = c.ig
        self.ib[:ng] = g.ib
        self.ib[ng:] = c.ib
        self.ibk[:ng] = g.ibk
        self.ibk[ng:] = c.ibk
        self.iu[:ng] = g.iu
        self.iu[ng:] = c.iu

    def combine(self, g, c):
        wg = np.where(g.ig == 1)
        wc = np.where(c.ig == 0)
        ng = len(wg[0])
        nc = len(wc[0])
        n = ng+nc
        self.eg = g.e0
        self.ec = c.e0
        self.e0 = g.e0
        self.e = np.zeros(n, dtype=float)
        self.p = np.zeros(n, dtype=int)
        self.j = np.zeros(n, dtype=int)
        self.c = np.chararray(n, itemsize=32)
        self.v = np.chararray(n, itemsize=3)
        self.s = np.chararray(n, itemsize=48)
        self.n = np.chararray(n, itemsize=128)
        self.ig = np.zeros(n, dtype=int)
        self.ib = np.zeros(n, dtype=int)
        self.ibk = np.zeros(n, dtype=int)
        self.iu = np.zeros(n, dtype=int)
        self.e[:ng] = g.e[wg]
        self.e[ng:] = c.e[wc]
        self.e = self.e - self.e0
        self.p[:ng] = g.p[wg]
        self.p[ng:] = c.p[wc]
        self.j[:ng] = g.j[wg]
        self.j[ng:] = c.j[wc]
        self.c[:ng] = g.c[wg]
        self.c[ng:] = c.c[wc]
        self.v[:ng] = g.v[wg]
        self.v[ng:] = c.v[wc]
        self.s[:ng] = g.s[wg]
        self.s[ng:] = c.s[wc]
        self.n[:ng] = g.n[wg]
        self.n[ng:] = c.n[wc]
        self.ig[:ng] = g.ig[wg]
        self.ig[ng:] = c.ig[wc]
        self.ib[:ng] = g.ib[wg]
        self.ib[ng:] = c.ib[wc]
        self.ibk[:ng] = g.ibk[wg]
        self.ibk[ng:] = c.ibk[wc]
        self.iu[:ng] = g.iu[wg]
        self.iu[ng:] = c.iu[wc]

    def read_chianti(self, fn):
        ks = {'s':0, 'p':1, 'd':2, 'f':3, 'g':4, 'h':5, 'i':6, 'k':7, 'l':8, 'm':9}
        s = fn.split('/')[-1]
        s = s[:-6].split('_')
        a = s[0].capitalize()
        k = int(s[1])
        z = fac.ATOMICSYMBOL.index(a)
        k = z-k+1
        with open(fn, 'r') as f:
            x = f.readlines()
            for n in range(len(x)):
                a = x[n]
                if a.strip() == '-1':
                    break
            d = x[:n]
            d1 = [x[45:].split() for x in d]
            self.z = z
            self.asym = a
            self.ilev = np.array([int(x[:8])-1 for x in d])
            self.ib = self.ilev.copy()
            self.ib[:] = -1
            self.nele = self.ilev.copy()
            self.nele[:] = k
            self.e = np.array([float(x[4]) for x in d1])*const.hc*1e-8
            e1 = np.array([float(x[3]) for x in d1])
            w = np.where(e1 > 0)[0]
            if len(w) > 0:
                self.e[w] = e1[w]*const.hc*1e-8                
            self.j = np.array([int(float(x[2])*2+0.1) for x in d1])
            self.s = np.array([x[12:45].strip() for x in d])
            self.p = self.j.copy()
            for i in range(len(self.s)):
                x = self.s[i].split(' ')
                self.p[i] = 0
                self.s[i] = ''
                for a in x:
                    b = a.split('(')
                    if len(b) > 1:
                        a = b[0]
                    else:
                        b = a.split(')')
                        if len(b) > 1:
                            a = b[-1]
                            if len(a) == 0:
                                continue
                    na = len(a)
                    for j in range(na):
                        if not a[j].isdigit():
                            self.s[i] = self.s[i]+'.'+a
                            if j == na-1:
                                self.s[i] = self.s[i]+'1'
                                nq = 1
                            else:
                                nq = int(a[j+1:])
                            self.p[i] = self.p[i] + ks[a[j]]*nq
                self.p[i] = self.p[i]%2
                self.s[i] = self.s[i][1:]
            self.c = self.s
            self.n = self.s
            self.wj = self.j+1
            self.e0 = self.e[0]
            self.ei = 0.0
            self.iu = np.array([0]*len(self.e))
            
    def read_atbase(self, f, zi=18, ki=2):
        if type(f) == type(''):
            r = load_atbase(f)
        else:
            r = f
        w = np.where((r[-1]==zi) & (r[1] == ki))[0]
        wi = np.where((r[-1]==zi) & (r[1] == ki+1))[0]
        w = np.append(w,wi[0])
        nw = len(w)
        self.z = zi
        self.asym = fac.ATOMICSYMBOL[zi]
        self.ilev = r[0][w]
        self.ib = self.ilev.copy()
        self.ib[:] = -1
        self.nele = np.int32(zi-r[1][w]+1)
        self.e = r[2][w]
        self.e0 = self.e[0]
        self.j = r[3][w]
        self.wj = r[3][w]+1.0
        self.p = r[4][w]
        self.s = np.array([x.decode() for x in r[5][w]])
        self.c = np.array([nqs(nlqs(x.replace('.',' '))).replace('a', '*').replace(' ', '.') for x in self.s])        
        self.n = np.array([x.decode() for x in r[12][w]])
        self.wj = r[13][w]
        w = np.where(self.nele == self.nele[0]-1)[0]
        self.iu = np.array([0]*len(self.e))
        if len(w) > 0:
            self.ei = self.e[w[0]]-self.e0
        else:
            self.ei = 0.0
        
    def __init__(self, f, ig=0, zi=0, ki=0):
        if f is None:
            return
        if zi > 0:
            self.read_atbase(f, zi=zi, ki=ki)
            return
        if len(f) > 6 and f[-6:] == '.elvlc':
            self.read_chianti(f)
            return
        (hlev,blev) = read_lev(f)
        b0 = blev[0]
        b0['NELE'] = np.repeat(b0['NELE'],len(b0['ILEV']))
        b0['ibk'] = np.repeat(0, len(b0['ILEV']))
        for i in range(1, len(blev)):
            b = blev[i]
            b['NELE'] = np.repeat(b['NELE'],len(b['ILEV']))
            b['ibk'] = np.repeat(i,len(b['ILEV']))
            for kn in b0.keys():
                b0[kn] = np.append(b0[kn], b[kn])

        self.nele = b0['NELE']
        if ki > 0:
            w = np.where(self.nele == ki)[0]
            for kn in b0.keys():
                b0[kn] = b0[kn][w]
            self.nele = self.nele[w]
        ks = {'s':0, 'p':1, 'd':2, 'f':3, 'g':4, 'h':5}
        if self.nele[0] <= 12:
            gc = [2, 2, 6, self.nele[0]-10, 0, 0]
        else:
            gc = [2, 2, 6, 2, self.nele[0]-12, 0]
        for m in range(4,6):
            for k in range(m):
                gc.append(0)
        if ig > 0:
            n = f.split('/')
            n = n[-2]
            cc = gc+[]
            if n != 'g':
                n1 = int(n[3:4])
                k1 = int(n[5:6])
                n2 = int(n[8:9])
                k2 = int(n[10:11])
                i1 = n1*(n1-1)/2 + k1
                i2 = n2*(n2-1)/2 + k2
                cc[i1] -= 1
                cc[i2] += 1
            self.cc = cc
        self.z = hlev['Z']
        self.asym = hlev['asym']
        self.e0 = hlev['E0']
        self.e = b0['ENERGY']
        self.ib = b0['IBASE']
        self.ibk = b0['ibk']
        self.p = b0['P']
        self.j = int32(b0['2J'])
        self.wj = b0['2J']+1
        #self.c = np.array([x.decode() for x in b0['ncomplex']])
        self.c = b0['ncomplex']
        self.v = b0['VNL']
        #self.s = np.array([x.decode() for x in b0['sname']])
        self.s = b0['sname']
        #self.n = np.array([x.decode() for x in b0['name']])
        self.n = b0['name']
        self.e = self.e + self.e0
        self.e0 = min(self.e)
        self.iu = np.array([int(x.rfind(')')<0) for x in self.n])
        self.ig = np.zeros(len(self.e), dtype=int)
        self.ilev = None
        w = np.where(self.nele == self.nele[0]-1)[0]
        if len(w) > 0:
            self.ei = self.e[w[0]]-self.e0
        else:
            self.ei = 0.0
        if ig > 0:
            nq = cc+[]
            for i in range(len(self.e)):
                x = self.s[i].split('.')
                for s in range(len(nq)):
                    nq[s] = 0
                for y in x:
                    n = int(y[0:1])
                    k = ks[y[1:2]]
                    s = n*(n-1)/2 + k
                    nq[s] = int(y[2:])
                self.ig[i] = 1
                for s in range(len(nq)):
                    if nq[s] != cc[s]:
                        self.ig[i] = 0
                        break

    def match(self, m, etol0=5.0, etol1=50.0, etol2=0.05, etolm=2.0, mc=2):
        self.idx = np.arange(len(self.e))
        self.em = np.zeros(len(self.e), dtype=float)
        self.em[:] = -1.0
        self.im = np.zeros(len(self.e), dtype=int)
        self.im[:] = -1
        self.cm = np.chararray(len(self.e),itemsize=64)
        self.cm[:]=b'.'
        if m == None:
            return
        w = np.where(self.nele == self.nele[0]-1)[0]
        if len(w) > 0 and m.ei > 0:
            w0 = w[0]
            ei = self.e[w0]-self.e0            
            self.im[w] = -1
            self.em[w] = (self.e[w]-self.e0)+(m.ei-ei)
            self.cm[w] = b'.'

        if mc == 0:
            cs = np.array(['**%d'%k for k in m.nele])
            cs0 = np.array(['**%d'%k for k in self.nele])
        else:  
            cs = ['']*len(m.c)
            cs0 = ['']*len(self.c)
            if mc == 1:
                for i in range(len(cs)):
                    cs[i],ss,nn = fac.FillClosedShell(m.nele[i], m.c[i], m.s[i], m.n[i])
                for i in range(len(cs0)):
                    cs0[i],ss0,nn = fac.FillClosedShell(self.nele[i], self.c[i], self.s[i], self.n[i])
            else:
                for i in range(len(cs)):
                    cs[i] = remove_closed(m.s[i])
                for i in range(len(cs0)):
                    cs0[i] = remove_closed(self.s[i])
            cs = np.array(cs)
            cs0 = np.array(cs0)
        uc = np.unique(cs)
        imd = np.zeros(len(m.s),dtype=np.int32)
        js = self.j.copy()
        ps = self.p.copy()
        w = np.where(self.iu > 0)[0]
        if len(w) > 0:
            js[w] = -1
            ps[w] = -1
        jm = m.j.copy()
        pm = m.p.copy()
        w = np.where(m.iu > 0)[0]
        if len(w) > 0:
            jm[w] = -1
            pm[w] = -1
        for c in uc:
            ns = len(c)
            for p in [0, 1]:
                ws = np.where((ps == p)&(cs0==c))[0]
                wm = np.where((pm == p)&(cs==c))[0]
                #print([c,p,len(ws),len(wm)])
                if len(ws) == 0 or len(wm) == 0:
                    continue
                jmin = max(min(js[ws]),min(jm[wm]))
                jmax = min(max(js[ws]),max(jm[wm]))
                for j in range(jmin,jmax+1,1):
                    w0 = np.where((ps == p) &
                                  (js == j) &
                                  (cs0 == c))[0]
                    n0 = len(w0)
                    ew0 = self.e[w0]-self.e0
                    w1 = np.where((pm == p) &
                                  (jm == j) &
                                  (cs == c))[0]
                    ew1 = m.e[w1] - m.e0
                    n1 = len(w1)
                    if (n1 == 0):
                        continue
                    if (n0 == 0):
                        continue
                    i0 = 0
                    i1 = 0
                    while (i0 < n0 and i1 < n1):
                        wi0 = w0[i0]
                        wi1 = w1[i1]
                        dex = min(etol1, etol0*self.nele[0])
                        if (m.j[wi1] < 0 and etol2 > 0):
                            dex *= etol2
                        dex = max(0.25, dex)
                        dei = ew0[i0]-ew1[i1]
                        if dei < 0 and n0-i0 > n1-i1:
                            dej = ew0[i0+1]-ew1[i1]
                        elif dei > 0 and n1-i1 > n0-i0:
                            dej = ew0[i0]-ew1[i1+1]
                        else:
                            dej = 1e31
                        dei = abs(dei)
                        dej = abs(dej)
                        if dei < etolm or (dei < dex and dej > dei):
                            if m.ilev is None:
                                self.im[wi0] = wi1
                            else:
                                self.im[wi0] = m.ilev[wi1]
                            self.em[wi0] = ew1[i1]
                            self.cm[wi0] = m.s[wi1]
                            imd[wi1] = 1
                            i0 += 1
                            i1 += 1
                        elif ew0[i0] < ew1[i1]:
                            i0 += 1
                        else:
                            i1 += 1
        self.cm = np.array([x.decode() for x in self.cm])
        
    def write(self, fn):
        f = open(fn, 'w')
        for i in range(len(self.e)):
            if self.ilev is None:
                ik = i
            else:
                ik = self.ilev[i]
            em = self.em[i]
            if i == 0 or em >= 0:
                de = self.e[i]-self.e0-self.em[i]
            else:
                em = 0.0
                de = 0.0
            s = '%4d %4d %15.8E %15.8E %10.3E %4d %4d %4d %-32s %-84s %-48s\n'%(ik,self.im[i],self.e[i]-self.e0,em,de,self.wj[i],self.j[i],self.p[i],self.s[i],self.n[i],self.cm[i])
            f.write(s)
        f.close()

    def grotian(self, k, op=0, color='k', emin=0, emax=1e30):
        w = np.where(self.nele == k)[0]
        if len(w) == 0:
            return
        ek = self.e[w] - self.e[w[0]]
        s = np.where((ek>=emin)&(ek<=emax))[0]
        if len(s) == 0:
            return
        if op == 0:
            pylab.clf()
        ki = self.z-k+1
        xk = [ki-0.25, ki+0.25]
        for i in s:
            ei = ek[i]
            pylab.plot(xk, [ei, ei], color=color)
        if op == 0:
            pylab.xlabel('Ionization Stage')
            pylab.ylabel('Energy (eV)')
            
def strnum(s):
    s = s.replace('"','').replace('[','').replace(' ','')
    if len(s) == 0:
        return 0.0        
    for i in range(len(s)):
        if not (s[i].isdigit() or s[i]=='.'):
            break
    return float(s[:i])

def valid_nistlev(fn):
    with open(fn) as f:
        for i,line in enumerate(f):
            line = line.replace('\,',' or ')
            yield line
            
class MLEV:
    def __init__(self, f, md=1):
        if f == None:
            return
        self.ilev = None
        if md == 0:
            self.e = np.transpose(np.loadtxt(f, usecols=3, dtype='float', skiprows=1, delimiter=' ; '))
            j = np.transpose(np.loadtxt(f, usecols=1, dtype='float', skiprows=1, delimiter=' ; ', converters={1:lambda x: eval('2*'+x)}))
            self.j = np.int32(j)
            pc = np.transpose(np.loadtxt(f, usecols=2, dtype='string', skiprows=1, delimiter=' ; '))
            self.p = np.int32(pc == 'o')
            self.s = np.transpose(np.loadtxt(f, usecols=0, dtype='string', skiprows=1, delimiter=' ; '))
            self.c = self.s.copy()
            self.n = self.s.copy()
            for i in range(len(self.s)):
                rq = nlqs(self.s[i].replace('.', ' '))
                self.c[i] = nqs(rq).replace(' ', '.').replace('a', '*')
                self.s[i] = cfgnr(rq).replace(' ', '.')
                self.n[i] = self.s[i]
            self.ei = 0.0
            self.e0 = self.e[0]
            self.iu = np.array([0]*len(self.e))
        else:
            r = np.loadtxt(valid_nistlev(f), unpack=1, delimiter=',', dtype=str, ndmin=2)
            r[1] = np.array([str(x).strip() for x in r[1]], dtype='<U128')
            w0 = np.where(r[1] == 'Limit')
            ri = r[:,w0[0]]
            w0 = np.where(r[1] != 'Limit')
            r = r[:,w0[0]]
            self.c = np.array([str(x).replace('?','').strip() for x in r[0]],dtype='<U128')
            self.s = self.c.copy()
            self.n = self.c.copy()
            self.t = np.array([str(x).replace('?','').strip() for x in r[1]])
            self.j = np.array([int(2*eval(x.replace('?','').split('or')[0])) for x in r[2]])
            self.wj = self.j+1
            self.p = np.array([int(len(x)>0 and x[-1]=='*') for x in self.t])        
            self.e = np.array([strnum(x) for x in r[4]])*const.Ryd_eV
            self.e0 = self.e[0]
            self.iu = np.array([0]*len(self.e))
            self.ilev = np.array([int(x.split('.')[-1]) for x in r[-1]])-1
            self.nele = np.zeros(len(self.c),dtype=np.int32)
            fs = f.split('/')[-1].split('-')
            self.z = fac.ATOMICSYMBOL.index(fs[0])
            self.nele[:] = 1+self.z-int(fs[1].split('.')[0])
            if len(ri[0]) > 0:
                self.ei = strnum(ri[4,0])*const.Ryd_eV
            else:
                gp = fac.GetGroundProp(self.z, self.nele[0])
                self.ei = gp[3]
            for i in range(len(self.c)):
                a = self.c[i].split(" ")
                a = a[0].replace('(', '.(')                
                a = a.replace(')', ').')
                a = a.split(".")
                tc = ''
                for bs in a:
                    if len(bs) == 0:
                        continue
                    bs = bs.split('<')
                    for b in bs:
                        if len(b) == 0:
                            continue
                        b = b.split('>')[-1]
                        if len(b) == 0:
                            continue
                        if b[0].isdigit():                        
                            if (not b[-1].isdigit()):
                                b += '1'
                            tc += '.'+b
                rq = nlqs(tc[1:].replace('.', ' '))
                self.c[i] = nqs(rq).replace(' ', '.').replace('a', '*')
                self.s[i] = cfgnr(rq).replace(' ', '.')
                self.n[i] = self.s[i]
    
def aflev(d0, d1, a, n):
    if (d0 != None and len(d0) > 0):
        r0 = cflev(d0, a, 0, n)
    else:
        r0 = None
    if (d1 != None and len(d1) > 0):
        r1 = cflev(d1, a, 12, n)
    else:
        r1 = None
    if r0 == None:
        return r1
    if r1 == None:
        return r0
    r = FLEV(None)
    r.concat(r0, r1)
    r.sort()
    return r

def cflev(d, a, nj, n):
    if nj == 0:
        return pjflev(d, a, 'a', 'a', n)
    f0 = None
    for p in [0, 1]:
        for j in range(nj):
            j2 = j*2
            if f0 == None:
                f0 = pjflev(d, a, p, j2, n)
            else:
                f1 = pjflev(d, a, p, j2, n)
                if f1 != None:
                    fc = FLEV(None)
                    fc.concat(f0, f1)
                    f0 = fc
    if f0 != None:
        f0.sort()
    return f0

def pjflev(d, a, p, j, n):
    if (type(p) == type(0)):
        p = '%d'%p
        j = '%d'%j

    f = '%s/p%sj%s/g/%s%02di00a.en'%(d,p, j, a, n)
    try:
        f0 = FLEV(f)
    except:
        f0 = None
    for n1 in [2, 3]:
        for k1 in range(0, n1):
            for n2 in [3, 4, 5]:
                for k2 in range(0, n2):
                    f = '%s/p%sj%s/g_n%dk%d_n%dk%d/%s%02di00a.en'%(d,p,j,n1,k1,n2,k2,a,n)
                    if f0 == None:
                        try:
                            f0 = FLEV(f)
                        except:
                            pass
                    else:
                        try:
                            f1 = FLEV(f)
                            fc = FLEV(None)
                            fc.concat(f0, f1)
                            f0 = fc
                        except:
                            pass
    if f0 != None:
        f0.sort()
    return f0

def mflev(a, n, df0, df1, dm, fw):
    #dm = '/Users/yul20/atomic/juan/mrmp_results'
    #df0 = '/Users/yul20/atomic/juan/mbpt2l'
    #df1 = '/Users/yul20/atomic/juan/mbpt2m'
    if n == 11:
        iso = 'na'
    elif n == 12:
        iso = 'mg'
    elif n == 13:
        iso = 'al'
    elif n == 17:
        iso = 'cl'
    elif n == 18:
        iso = 'ar'
    else:
        iso = None
    if iso != None and dm != None and dm != 'None':
        fm = '%s/%s26_mrmp2_levels.txt'%(dm, iso)
    else:
        fm = None
    if (df0 == 'None'):
        df0 = None
    if (df1 == 'None'):
        df1 = None
    r0 = aflev(df0, df1, a, n)
    r0.e = r0.e - r0.e0
    if fm != None:
        r1 = MLEV(fm)
    else:
        r1 = None
    r0.match(r1)
    #fw = 'mf%d.txt'%n
    r0.write(fw)
    return r0

def NISTCorr(ff, fn, fo):
    r0 = FLEV(ff)
    r1 = MLEV(fn, md=1)
    r0.match(r1)
    r0.write(fo)

def EnergyMatch(rg, rn, rv, rg1, rv1):
    if rg is None:
        return None
    rg0 = None
    if not rn is None:
        rg0 = rg.copy()
        rg0.match(rn)
        if rg0.ei > 0:
            ei = rg0.ei + rg0.e[0]
            w = np.where(rg0.e > ei)[0]
            rg0.em[w] = rg0.e[w]-rg0.e0
        w = np.where(rg0.im >= 0)[0]
        if len(w) > 0:
            rg0.im[w] = -100-rg0.im[w]
        uc = np.unique(rg0.c)
        for c in uc:
            w = np.where((rg0.im <= -100)&(rg0.c == c)&(rg0.nele == rg0.nele[0]))[0]
            if len(w) > 0:
                ade = np.median(rg0.em[w]-(rg0.e[w]-rg0.e[0]))
                w1 = np.where((rg0.im > -100)&(rg0.c == c))[0]
                if len(w1) > 0:
                    rg0.em[w1] = (rg0.e[w1]-rg0.e0)+ade
                    rg0.im[w1] = -99
        if rn.ei > 0:
            w = np.where(rg0.nele == rg0.nele[0]-1)[0]
            if len(w) > 0:
                rg0.em[w] += rn.ei-rg0.em[w[0]]
                rg0.im[w] = -98
        iu = np.array([x.rfind(')') for x in rg0.n])
        w = np.where(iu == -1)[0]
        if len(w) > 0:
            rg0.im[w] = -1
            rg0.em[w] = 0.0

    if rv is None:
        return rg0

    rg.match(rv)
    rg.em[0] = rv.e[0] - rg.e[0]
    w = np.where(rg.nele == rg.nele[0]-1)[0]
    rg.em[w] = rg.e[w] - rg.e[0]
    rg.im[w] = -1
    if (not rg1 is None) and (not rv1 is None):
        rg1.match(rv1)
        w1 = np.where(rg1.im >= 0)[0]
        if len(w1) > 0:
            de = (rv1.e0 - rv.e0)-(rg1.e0 - rg.e0)
            rg.em[w[w1]] += rg1.em[w1]-(rg1.e[w1]-rg1.e[0])
            rg.im[w[w1]] = -3
    iu = np.array([x.rfind(')') for x in rg.n])
    w = np.where(iu == -1)[0]
    if len(w) > 0:
        rg.im[w] = -1
        rg.em[w] = 0.0

    uc = np.unique(rg.c)
    for c in uc:
        w = np.where((rg.im != -1)&(rg.c == c))[0]
        if len(w) > 0:
            ade = np.median(rg.em[w]-(rg.e[w]-rg.e[0]))
            w1 = np.where((rg.im == -1)&(rg.c == c))[0]
            if len(w1) > 0:
                rg.em[w1] = (rg.e[w1]-rg.e0)+ade
                rg.im[w1] = -9
    if not rg0 is None:
        w = np.where((rg.im == -1)&(rg0.im <= -100)&(rg0.em > 0))[0]
        if len(w) > 0:
            rg.im[w] = rg0.im[w]
            rg.em[w] = rg0.em[w]

    return rg

def read_rp(f):
    d = {}
    if not os.path.exists(f):
        return d
    r = np.loadtxt(f, unpack=1, usecols=6, ndmin=1)
    s = np.loadtxt(f, unpack=1, usecols=5, dtype=str, ndmin=1)
    if (len(r) == 0):
        return d
    sn = [x[:-1] for x in s]
    for i in range(len(s)):
        d[s[i]] = r[i]
        if sn[i] in d:
            d[sn[i]] = 0.5*(d[sn[i]]+r[i])
        else:
            d[sn[i]] = r[i]
    return d

def read_rps(fs, ds):
    nd = len(ds)
    d = []
    for f in fs:
        d.append(read_rp(f))

    r = {}
    r['ds'] = np.array(ds)
    r['dx'] = r['ds']**(1/3.)
    for s in d[0].keys():
        r[s] = np.zeros(nd)
        for i in range(nd):
            if s in d[i]:
                r[s][i] = d[i][s]*const.Hartree_eV
            else:
                r[s][i] = 0.0
    return r

def read_rps_zk(z, k, i, odir):
    p = '%s/%s/k%02d/%s%02d'%(odir,fac.ATOMICSYMBOL[z],k,fac.ATOMICSYMBOL[z],k)
    t = np.loadtxt(p+'a.tdg', unpack=1, ndmin=2)
    nd = int(t[3][i])
    ds = np.exp(np.linspace(np.log(t[1][i]), np.log(t[2][i]), nd))
    fs = ['%sd%02dt%02db.rp'%(p,j,i) for j in range(nd)]    
    ds = np.append([0.0], ds)
    fs = [p+'b.rp'] + fs
    r = read_rps(fs, ds)
    r['z'] = z
    r['k'] = k
    r['zp'] = z-k+1
    r['it'] = i
    r['ts'] = t[0]
    if len(t) > 4:
        r['ts0'] = t[5]
        r['tzs'] = t[4][0]
    else:
        r['ts0'] = r['ts']
        r['tzs'] = 0.0
    return r

def interp_ipd_at(s, r0, d, eth=1e-3, ood=0):
    xd = r0['ds'][1:]
    yd = r0[s][1:] - r0[s][0]
    e0 = r0[s][0]
    w = np.where(r0[s][1:] < e0*eth)[0]
    n = len(w)
    if n == 0:
        return jsp(d, t0, zp, 1.0)
    xd = xd[w]
    yd = yd[w]
    x = np.log(d)
    xi = np.log(xd)
    yi = np.log(yd)
    i0 = r0['it']
    t0 = r0['ts'][i0]
    zp = r0['zp']
    dd = 1.025
    dx = np.log(dd)
    if x < xi[0]:
        if n == 1 or ood//10 == 0:
            y0 = jsp(d, t0, zp, 1.0)
            y1 = jsp(xd[0], t0, zp, 1.0)
            r = yd[0]*(y0/y1)
            if n > 1:
                y2 = jsp(d*dd, t0, zp, 1.0)
                k0 = (yi[1]-yi[0])/(xi[1]-xi[0])
                k1 = np.log(y2/y0)/dx
                r = r*(d/xd[0])**(k0-k1)
        else:
            k0 = (yi[1]-yi[0])/(xi[1]-xi[0])
            r = np.exp(yi[0] + k0*(x-xi[0]))
        return r
    if x > xi[-1]:
        if n == 1 or ood%10 == 0:
            y0 = jsp(d, t0, zp, 1.0)
            y1 = jsp(xd[-1], t0, zp, 1.0)
            r = yd[-1]*(y0/y1)
            if n > 1:
                y2 = jsp(d*dd, t0, zp, 1.0)
                k0 = (yi[-1]-yi[-2])/(xi[-1]-xi[-2])
                k1 = np.log(y2/y0)/dx
                r = r*(d/xd[-1])**(k0-k1)
        else:
            k0 = (yi[-1]-yi[-2])/(xi[-1]-xi[-2])
            r = np.exp(yi[-1] + k0*(x-xi[-1]))
        return r
    return np.exp(np.interp(x, xi, yi))

def interp_ipd(z, k, ds, ts, ss, odir=None, rs=None,
               eth=1e-3, rr=False, oot=1, ood=0):
    if (odir is None) and (rs is None):
        print('must have odir or rs')
        return
    if type(ss) == type(''):        
        ss = [ss]
    if type(ds) == type(0) or type(ds) == type(0.0):
        ds = [ds]
    if type(ts) == type(0) or type(ts) == type(0.0):
        ts = [ts]
    ns = len(ss)
    nd = len(ds)
    nti = len(ts)    
    ys = np.zeros((ns,nti,nd))
    if not (odir is None):
        p = '%s/%s/k%02d/%s%02d'%(odir,fac.ATOMICSYMBOL[z],k,
                                  fac.ATOMICSYMBOL[z],k)
        r = np.loadtxt(p+'a.tdg', unpack=1, ndmin=2)
        xt = r[0]
    else:
        xt = rs[k][0]['ts']
    nt = len(xt)
    for m in range(nti):
        t = ts[m]
        w = np.where(xt > t)[0]
        if len(w) == 0:
            i1 = nt-1
            if oot//10 > 0:
                i0 = i1-1
            else:
                i0 = i1
        else:
            i1 = w[0]
            if i1 == 0:
                if oot%10 > 0:
                    i0 = 0
                    i1 = 1
                else:
                    i0 = 0
            else:
                i0 = i1-1
        if rs is None:
            r0 = read_rps_zk(z, k, i0, odir)
            if i1 != i0:
                r1 = read_rps_zk(z, k, i1, odir)
            else:
                r1 = r0
        else:
            if odir is None:
                rp0 = rs[k][i0]
                rp1 = rs[k][i1]
            else:
                rp0 = rs[0]
                rp1 = rs[1]
            r0 = None
            r1 = None
            if i0 == rp0['it']:
                r0 = rp0
            elif i0 == rp1['it']:
                r0 = rp1
            if i1 == rp1['it']:
                r1 = rp1
            elif i1 == rp0['it']:
                r1 = rp0
            if r0 is None:        
                r0 = read_rps_zk(z, k, i0, odir)
            if i1 == i0:
                r1 = r0
            elif r1 is None:
                r1 = read_rps_zk(z, k, i1, odir)
        rsr = (r0,r1)
        zp = z-k+1
        for i in range(ns):
            s = ss[i]
            for j in range(nd):
                d = ds[j]
                y0 = interp_ipd_at(s, r0, d, eth=eth, ood=ood)
                if i1 != i0:
                    y1 = interp_ipd_at(s, r1, d, eth=eth, ood=ood)
                    dt = np.log(xt[i1]/xt[i0])
                    dt0 = np.log(t/xt[i0])
                    y = np.exp(np.log(y0)+dt0*np.log(y1/y0)/dt)
                elif i0 == 0:
                    j0 = jsp(d, t, zp, 1.0)
                    j1 = jsp(d, xt[0], zp, 1.0)
                    y = y0*(j0/j1)
                else:
                    j0 = jsp(d, t, zp, 1.0)
                    j1 = jsp(d, xt[-1], zp, 1.0)
                    y = y0*(j0/j1)
                ys[i,m,j] = y

    ys = np.squeeze(ys)
    if (len(ys.shape) == 0):
        ys = float(ys)
    if rr:
        return ys,rsr
    return ys

def read_ipd(fn):
    with open(fn, 'rb') as f:
        d = f.read()
    i0 = 0
    i1 = 28
    zk,ndm,nt,t0,dt = struct.unpack('=iiidd', d[i0:i1])
    tzs = (dt//100)/1e4
    dt = (dt - 100*(dt//100))
    t1 = t0 + (nt-1)*dt
    ts0 = np.exp(np.linspace(t0, t1, nt))
    z = zk%256
    kk = zk//256
    k1 = kk%256
    k0 = kk//256
    if k0 == 0:
        k0 = 1
    if k1 == 0:
        k1 = z
    rs = []
    for k in range(z+1):
        rs.append([])
    for k in range(k0, k1+1):
        rk = []
        for p in range(nt):
            i0 = i1
            i1 = i1+4        
            ns = struct.unpack('i', d[i0:i1])[0]
            if ns == 0:
                continue
            r = {}
            r['z'] = z
            r['k'] = k
            r['zp'] = z-k+1
            r['it'] = p
            r['tzs'] = tzs
            r['ts0'] = ts0
            r['ts'] = ts0
            if tzs > 0:
                r['ts'] = ts0*(z-k+1)**tzs
            for j in range(ns):
                i0 = i1
                i1 = i1 + 3*4 + 3*8
                n,m,nd,d0,dd,e0 = struct.unpack('=iiiddd', d[i0:i1])
                if nd == 0:
                    continue
                ipd = np.zeros(nd)
                for t in range(nd):
                    i0 = i1
                    i1 = i1 + 8
                    ipd[t] = struct.unpack('d', d[i0:i1])[0]
                if j == 0:
                    d1 = d0 + (nd-1)*dd
                    ds = np.exp(np.linspace(d0, d1, nd))
                    ds = np.append([0.0], ds)
                    r['ds'] = ds
                    r['dx'] = ds**(1/3.)
                es = np.append([-e0], ipd-e0)
                ss = '%d%s'%(n,fac.SPECSYMBOL[m])
                r[ss] = es
            rk.append(r)
        rs[k] = rk
    return rs

def tab_ipd(z, odir, wdir='', k0=0, k1=0, md=0, ifill=True, eth=1e-3):
    if k0 == 0:
        k0 = 1
    if k1 == 0:
        k1 = z
    a = fac.ATOMICSYMBOL[z]
    if md == 0:
        ms = 'b'
    else:
        ms = 'a'
    if wdir == '':
        fn = '%s/%s/%s%02d%02d%s.es'%(odir,a,a,k0,k1,ms)
    else:
        fn = '%s/%s%02d%02d%s.es'%(wdir,a,k0,k1,ms)
    if md == 0:
        f = open(fn, 'wb')
    else:
        f = open(fn, 'w')

    print('header: z=%d k=%d'%(z,k0))
    r = read_rps_zk(z, k0, 0, odir)
    ts = r['ts0']
    tzs = r['tzs']
    nt = len(ts)
    t0 = np.log(ts[0])
    t1 = np.log(ts[-1])
    dt = np.log(ts[1]/ts[0])
    if (tzs > 0):
        dt = dt + 1e6*tzs
    ndm = len(r['ds'])-1
    if md == 0:
        zk = z
        if not ifill:
            if k1 < z:
                zk = 256*k1 + zk
            if k0 > 1:
                zk = 256*256*k0 + zk
        f.write(struct.pack('iii', zk, ndm, nt))
        f.write(struct.pack('dd', t0, dt))
    else:
        s = '%3d %3d %3d %15.8E %15.8E %15.8E\n'%(z, ndm, nt, t0, t1, dt)
        f.write(s)
    
    for k in range(1, z+1):
        if k < k0 or k > k1:
            if ifill:
                for p in range(nt):
                    if md == 0:
                        f.write(struct.pack('i', 0))
                    else:
                        s = '%3d %15.8E %3d\n'%(p, ts[p], 0)
                        f.write(s)            
            continue        
        print('z=%d k=%d'%(z, k))
        for p in range(nt):
            r = read_rps_zk(z, k, p, odir)
            ds = r['ds'][1:]
            xd = np.log(ds)
            nn = []
            mm = []
            kk = []
            for ks in r.keys():
                try:
                    m = fac.SPECSYMBOL.index(ks[-1])
                    n = int(ks[:-1])
                    nn.append(n)
                    mm.append(m)
                    kk.append(ks)
                except:
                    m = -1
                    n = 0
            if md == 0:
                f.write(struct.pack('i', len(nn)))
            else:
                s = '%3d %15.8E %3d\n'%(p, ts[p], len(nn))
                f.write(s)
            nm = np.array(nn)*100+np.array(mm)
            ik = np.argsort(nm)
            for j in range(len(ik)):
                i = ik[j]
                ks = kk[i]
                n = nn[i]
                m = mm[i]
                y = r[ks][1:]
                e0 = r[ks][0]
                w = np.where(y < e0*eth)[0]
                if len(w) == 0:
                    i0 = 0
                    i1 = 0
                    nd = 0
                    d0 = 0
                    dd = 0
                else:
                    i0 = w[0]
                    i1 = w[-1]+1
                    nd = i1-i0
                    if (nd > len(w)):
                        y[i0:i1] = np.interp(xd[i0:i1], xd[w], y[w])
                    d0 = xd[i0]
                    d1 = xd[i1-1]
                    if nd <= 1:
                        dd = 0.0
                    else:
                        dd = xd[i0+1]-xd[i0]
                if md == 0:
                    f.write(struct.pack('iii', n, m, nd))
                    f.write(struct.pack('ddd', d0, dd, -e0))
                else:
                    s = '%3d %3d %2d %2d %3s %3d %15.8E %3d %15.8E %15.8E %15.8E %15.8E\n'%(z, k, n, m, ks, p, ts[p], nd, d0, d1, dd, -e0)
                    f.write(s)
                if nd > 0:
                    for i in range(i0,i1):
                        a = y[i]-e0
                        if md == 0:
                            f.write(struct.pack('d', a))
                        else:
                            if i < i1-1:
                                f.write('%15.8E '%a)
                            else:
                                f.write('%15.8E\n'%a)
    f.close()
                    
def CorrCLow(r, d, eden, md=0):
    de = np.zeros(len(r.e))
    for j in range(len(r.e)):
        k = r.nele[j]
        c = r.c[j]
        s = r.s[j]
        n = r.n[j]
        nc, ns, nn = fac.FillClosedShell(k, c, s, n)
        a = nn.split('.')
        for b in a:
            i = b.rfind('(')
            b = b[:i]
            i = b.rfind('-')
            if i < 0:
                i = b.rfind('+')
            q = int(b[i+1])
            if md == 0:
                s = b[:i+1]
            else:
                s = b[:i]
            if s in d:
                e0 = d[s][0]
                xi = np.log(eden)
                y = d[s]
                w = np.where((d['ds'] > 0) & (d[s] < 0.0))[0]
                if len(w) == 0:
                    de[j] = 1e31
                    break
                x = np.log(d['ds'][w])
                y = (d[s][w]-d[s][0])
                yi = np.interp(xi, x, y)
                if yi >= -d[s][0]:
                    de[j] = 1e31
                    break
                de[j] = de[j] + q*yi
            else:
                de[j] = 1e31
                break
    return de

def jsp(d, t, zp, zs):
    zs1 = zs+1.0
    ta = t/const.Hartree_eV
    da = d*const.RBohr**3
    di2 = 4*np.pi*zs1*da/ta
    di = np.sqrt(di2)
    k = zp*di/ta
    j = ((3*zs1*k+1)**(2/3)-1.)/(2*zs1)
    
    return j*t

def ipd_more(d, t, zp, zs):
    di = d/zs
    ra = 0.62*(1/(di*1e24))**(1./3)
    rd = 743.4*np.sqrt(t/(d*1e24)/(1+zs))
    r = rd/ra
    j = zp*(((1+r**3))**(2./3)-r**2)*2.16e-7/ra
    
    return j

def ipd_ek(d, t, zp, zs):
    j = 2.3e-7*(zp+1.)*((1+1./zs)*d*1e24)**(1/3.)

    return j

def jsp_zd(de, t, zp, zs):
    ta = t/const.Hartree_eV
    ea = de/const.Hartree_eV
    a = 1.5*zp/ea
    d0 = zp/(4*np.pi/3*a**3)
    d1 = zp/ea
    d1 = ta/(4*np.pi*(zs+1.)*d1*d1)
    u = 1/const.RBohr**3
    d0 = d0*u
    d1 = d1*u
    dmin = min(d0, d1)
    while (jsp(dmin, t, zp, zs) > de):
        dmin = dmin*2.0
    dmax = max(d0, d1)
    while (jsp(dmax, t, zp, zs) < de):
        dmax = dmax*2.0

    d = 0.5*(dmin+dmax)
    while (dmax-dmin > 1e-5*d):
        r = jsp(d, t, zp, zs)
        if r > de:
            dmax = d
        elif r < de:
            dmin = d
        else:
            break
        d = 0.5*(dmin+dmax)
    return d


def jj2lsj(pref, dd='.', ex='jj2lsj'):
    i = 0;
    fb = '%s_%03d'%(pref,i)
    ofn = '%s.LS'%(pref)
    r = os.system('rm -rf %s/%s'%(dd,ofn))
    while (True):
        if (not os.path.exists('%s/%s.c'%(dd,fb))):
            break
        dt = datetime.datetime.now()
        print('%s %s %s @ %s'%(dd,fb,ofn,dt))
        with open('%s/jj2lsj.in'%(dd),'w') as f:
            f.write('%s\n'%fb)
            f.write('Y\n')
            f.write('Y\n')
            f.write('Y\n')
        r = os.system('cd %s; %s < jj2lsj.in > jj2lsj.out 2>&1'%(dd,ex))
        if (os.path.exists('%s/%s.lsj.lbl'%(dd,fb))):
            if (not os.path.exists('%s/%s'%(dd,ofn))):
                r = os.system('cd %s; cat %s.lsj.lbl > %s'%(dd,fb,ofn))
            else:
                r = os.system('cd %s; cat %s.lsj.lbl >> %s'%(dd,fb,ofn))
        i = i + 1        
        fb = '%s_%03d'%(pref,i)
        ofn = '%s.LS'%(pref)
