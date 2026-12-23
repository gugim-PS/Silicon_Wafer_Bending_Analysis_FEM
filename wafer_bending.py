#!/usr/bin/env python3
"""Linear Kirchhoff-Morley FEM of a vertically oriented silicon wafer.

Bending only, isotropic material, bilateral mean-displacement supports.
Not a unilateral contact or fracture model. Units: mm, N, MPa.
Reproduces the original 0.0682 N vertical-wafer calculation.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix, csr_matrix, bmat
from scipy.sparse.linalg import spsolve
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from matplotlib.colors import BoundaryNorm

RADIUS=150.0
H=1.0
E=130000.0
NU=0.28
F=0.0682
RHO_KG_MM3=2329.0/(1000.0**3)
G=9.81
LOAD_POINT=np.array([0.,150.])
R=RADIUS
SUPPORT_W=[10.,10.,10.]
DEPTH=3.


def setup_mesh(radius, spacing, side_dx):
    # Domain point grid + circular boundary nodes + special support/load nodes.
    vals = np.arange(-radius + spacing / 2, radius, spacing)
    xy = np.array([(x,y) for x in vals for y in vals if x*x + y*y < (radius-0.30*spacing)**2], float)
    yside = -np.sqrt(radius*radius - side_dx*side_dx)
    support = np.array([[-side_dx,yside],[side_dx,yside],[0.,-radius]])
    force_center = np.array([0.,radius])
    n_bound = max(90, round(2*np.pi*radius / spacing))
    angles = np.linspace(0, 2*np.pi, n_bound, endpoint=False)
    special = np.arctan2(np.vstack([support, force_center])[:,1],
                         np.vstack([support, force_center])[:,0]) % (2*np.pi)
    angles = np.unique(np.round(np.r_[angles, special], decimals=12))
    bdry = np.column_stack([radius*np.cos(angles),radius*np.sin(angles)])
    xy = np.unique(np.round(np.vstack([xy,bdry,support,force_center]), 9), axis=0)
    tri = Delaunay(xy).simplices.copy()
    # Enforce counter-clockwise triangles.
    va=xy[tri[:,1]] - xy[tri[:,0]]
    vb=xy[tri[:,2]] - xy[tri[:,0]]
    neg = va[:,0]*vb[:,1] - va[:,1]*vb[:,0] < 0
    tri[neg,1],tri[neg,2] = tri[neg,2].copy(),tri[neg,1].copy()
    return xy, tri, support, force_center

def local_plate(coords, edge_normals, bend_tensor):
    # Make local p2 polynomial basis well-scaled (x0,y0,h), 6 DOFs.
    origin=coords.mean(axis=0)
    h=np.sqrt(np.sum((coords[1]-coords[0])**2))
    local=(coords-origin)/h
    hmat=np.zeros((6,6))
    for row, (x,y) in enumerate(local):
        hmat[row,:] = [1.,x,y,x*x,x*y,y*y]
    pairs=[(0,1),(1,2),(2,0)]
    for j,(a,b) in enumerate(pairs):
        x,y=(local[a]+local[b])/2
        nx,ny=edge_normals[j]
        hmat[j+3,:]=[0.,nx/h,ny/h,2*x*nx/h,(y*nx+x*ny)/h,2*y*ny/h]
    h_inv=np.linalg.inv(hmat)
    # curvature vector = [dxx w, dyy w, 2 dxy w]
    p_hessian=np.array([[0,0,0,2,0,0],
                        [0,0,0,0,0,2],
                        [0,0,0,0,2,0]],float)/(h*h)
    B=p_hessian@h_inv
    v1,v2=coords[1]-coords[0],coords[2]-coords[0]
    area=0.5*abs(np.linalg.det(np.stack([v1,v2])))
    return area * B.T@bend_tensor@B, B, area

def build(mesh=5.):
    xy,tri,support,force_center=setup_mesh(RADIUS,mesh,120.)
    n=len(xy)
    edpairs=np.array([[0,1],[1,2],[2,0]])
    all_edges=np.sort(tri[:,edpairs].reshape(-1,2),axis=1)
    edges, edge_index=np.unique(all_edges,axis=0,return_inverse=True)
    edge_index=edge_index.reshape(-1,3)
    dv=xy[edges[:,1]]-xy[edges[:,0]]
    norm=np.c_[dv[:,1],-dv[:,0]] / np.linalg.norm(dv,axis=1)[:,None]
    elem_dof=np.c_[tri,n+edge_index]
    nd=n+len(edges)
    db=(E*H**3/(12*(1-NU*NU)))*np.array([[1,NU,0],[NU,1,0],[0,0,(1-NU)/2]])
    rows=[];cols=[];vals=[];B=np.empty((len(tri),3,6));areas=np.empty(len(tri))
    for i,ind in enumerate(tri):
        ke,B[i],areas[i]=local_plate(xy[ind],norm[edge_index[i]],db)
        dd=elem_dof[i]
        rows.extend(np.repeat(dd,6)); cols.extend(np.tile(dd,6));vals.extend(ke.ravel())
    K=coo_matrix((vals,(rows,cols)),shape=(nd,nd)).tocsr()
    cs=E/(1-NU*NU)*np.array([[1,NU,0],[NU,1,0],[0,0,(1-NU)/2]])
