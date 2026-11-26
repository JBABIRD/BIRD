import sys, os, glob, numpy as np, time
tool = os.path.basename(sys.argv[1]); args = sys.argv[2:]
if tool == 'simpleFoam':
    it = int([l.split()[1].rstrip(';') for l in open('system/controlDict') if l.startswith('endTime')][0])
    os.makedirs('postProcessing/forceCoeffs1/0', exist_ok=True)
    f = open('postProcessing/forceCoeffs1/0/coefficient.dat', 'w')
    f.write('# Force coefficients\n# dragDir : (1 0 0)\n# Time Cd Cd(f) Cd(r) Cl Cl(f) Cl(r) CmPitch CmRoll CmYaw Cs Cs(f) Cs(r)\n')
    r = np.random.default_rng(1)
    for n in range(1, it + 1):
        stop = [l for l in open('system/controlDict') if l.startswith('stopAt')][0]
        print('Time = %d\n\nsmoothSolver:  Solving for Ux' % n, flush=True)
        cd = 0.744 + 0.5 * np.exp(-n / 60) + 0.01 * r.standard_normal()
        f.write('%d %.6f 0 0 %.6f 0 0 0 0 0 0.001 0 0\n' % (n, cd, 0.12 + 0.005 * r.standard_normal())); f.flush()
        time.sleep(0.002)
        if 'writeNow' in stop:
            it = n; break
    f.close()
    # surface pressure on the body: centroids of the STL facets
    V = float([l.split('=')[1] for l in open('slipstream.txt') if l.startswith('speed')][0])
    pts = []
    for stl in glob.glob('constant/triSurface/*.stl'):
        b = open(stl, 'rb').read(); n = np.frombuffer(b[80:84], '<u4')[0]
        rec = np.frombuffer(b[84:84 + 50 * n], dtype=[('n', '<f4', 3), ('v', '<f4', 9), ('a', '<u2')])
        pts.append(rec['v'].reshape(-1, 3, 3).astype(float).mean(1))
    P = np.concatenate(pts)
    cp = np.clip(1 - 4 * (P[:, 2] / P[:, 2].max()), -1.5, 1)  # fake: high at the bottom, suction on top
    os.makedirs('postProcessing/surfacesCar/%d' % it, exist_ok=True)
    np.savetxt('postProcessing/surfacesCar/%d/pMean_car.raw' % it, np.column_stack([P, cp * 0.5 * V * V]), header='x y z pMean', comments='# ')
    # grid sample: drop points inside the car's box (fake "inside")
    G = []
    lines = [l for l in open('system/gridSampleDict').read().split('points', 1)[1].split('\n') if l.strip().startswith('(') and l.strip().endswith(')') and len(l.split()) == 3]
    G = np.array([list(map(float, l.strip().strip('()').split())) for l in lines if l.strip()])
    lo = P.min(0); hi = P.max(0)
    out = ~np.all((G > lo + 0.05) & (G < hi - 0.05), axis=1)
    G = G[out]
    U = np.column_stack([np.full(len(G), V), np.zeros(len(G)), 0.1 * V * np.sin(G[:, 0])])
    p = -0.1 * V * V * np.exp(-((G[:, 0] - 2) ** 2))
    os.makedirs('postProcessing/gridSample/%d' % it, exist_ok=True)
    np.savetxt('postProcessing/gridSample/%d/grid_pMean_UMean.xy' % it, np.column_stack([G, p, U]))
    print('End')
elif tool == 'snappyHexMesh' and os.environ.get('FAKE_FAIL'):
    print('--> FOAM FATAL ERROR: Cannot find point (1 2 3) in mesh (locationInMesh)'); sys.exit(1)
elif tool == 'snappyHexMesh':
    for d in [d for d in os.listdir('.') if d.startswith('processor')] or ['.']:
        os.makedirs(os.path.join(d, 'constant', 'polyMesh'), exist_ok=True)
    print('Finished meshing\nEnd')
elif tool == 'checkMesh':
    print('Mesh stats\n    cells:            8123456\nEnd')
elif tool == 'decomposePar':
    [os.makedirs('processor%d' % i, exist_ok=True) for i in range(4)]
    print('End')
else:
    print('%s %s\nEnd' % (tool, ' '.join(args)))
