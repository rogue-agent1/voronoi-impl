#!/usr/bin/env python3
"""voronoi_impl - Voronoi diagram and Delaunay triangulation."""
import sys, argparse, math, random

def dist(a, b): return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2)

def nearest_site(point, sites):
    return min(range(len(sites)), key=lambda i: dist(point, sites[i]))

def voronoi_grid(sites, w=80, h=40, xr=(0,100), yr=(0,100)):
    grid = [[0]*w for _ in range(h)]
    for r in range(h):
        for c in range(w):
            x = xr[0] + c*(xr[1]-xr[0])/w
            y = yr[0] + r*(yr[1]-yr[0])/h
            grid[r][c] = nearest_site((x,y), sites)
    return grid

def circumcircle(a, b, c):
    ax,ay = a; bx,by = b; cx,cy = c
    D = 2*(ax*(by-cy)+bx*(cy-ay)+cx*(ay-by))
    if abs(D) < 1e-10: return None, float("inf")
    ux = ((ax**2+ay**2)*(by-cy)+(bx**2+by**2)*(cy-ay)+(cx**2+cy**2)*(ay-by))/D
    uy = ((ax**2+ay**2)*(cx-bx)+(bx**2+by**2)*(ax-cx)+(cx**2+cy**2)*(bx-ax))/D
    return (ux,uy), dist((ux,uy), a)

def delaunay_brute(points):
    n = len(points); triangles = []
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                center, radius = circumcircle(points[i], points[j], points[k])
                if center is None: continue
                valid = True
                for l in range(n):
                    if l in (i,j,k) and False: continue
                    if l != i and l != j and l != k:
                        if dist(center, points[l]) < radius - 1e-8:
                            valid = False; break
                if valid: triangles.append((i,j,k))
    return triangles

def ascii_voronoi(sites, w=60, h=30):
    chars = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    grid = voronoi_grid(sites, w, h)
    lines = []
    for row in grid:
        lines.append("".join(chars[c % len(chars)] for c in row))
    return "\n".join(lines)

def main():
    p = argparse.ArgumentParser(description="Voronoi / Delaunay")
    p.add_argument("-n", type=int, default=8)
    p.add_argument("--demo", action="store_true")
    args = p.parse_args()
    if args.demo:
        random.seed(42)
        sites = [(random.uniform(10,90), random.uniform(10,90)) for _ in range(8)]
        print("=== Voronoi Diagram ===")
        print(ascii_voronoi(sites))
        print(f"\n{len(sites)} sites")
        if len(sites) <= 12:
            tris = delaunay_brute(sites)
            print(f"\nDelaunay: {len(tris)} triangles")
            for t in tris[:5]: print(f"  {t}")
    else: p.print_help()
if __name__ == "__main__": main()
