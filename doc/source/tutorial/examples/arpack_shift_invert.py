import matplotlib.pyplot as plt
import numpy as np

# Eigenvalues of a random nonsymmetric 100 x 100 matrix, split into the 5
# nearest sigma (inside the circle |lam - sigma| = r) and the rest. The hard
# coded values below were generated with
#
#     from scipy.linalg import eigvals
#     rng = np.random.default_rng(56)
#     A = rng.standard_normal((100, 100)) / np.sqrt(100)
#     lam = np.sort_complex(eigvals(A)).round(4)
#     sigma = 0.5
#     dist = np.sort(np.abs(lam - sigma))
#     r = round((dist[4] + dist[5]) / 2, 2)
#     lam_in = lam[np.abs(lam - sigma) < r]
#     lam_out = lam[np.abs(lam - sigma) > r]

sigma, r = 0.5, 0.17
lam_in = np.array([
    0.4626+0.0000j, 0.4763-0.0689j, 0.4763+0.0689j, 0.5461-0.1004j,
    0.5461+0.1004j,
])
lam_out = np.array([
    -0.9804-0.2045j, -0.9804+0.2045j, -0.8917+0.0000j, -0.8489-0.2596j,
    -0.8489+0.2596j, -0.7790-0.4381j, -0.7790+0.4381j, -0.7288+0.0000j,
    -0.7229+0.0000j, -0.7185-0.4943j, -0.7185+0.4943j, -0.6481-0.7144j,
    -0.6481+0.7144j, -0.5998-0.2040j, -0.5998+0.2040j, -0.5929-0.3598j,
    -0.5929+0.3598j, -0.5866-0.6461j, -0.5866+0.6461j, -0.5847+0.0000j,
    -0.5183-0.1336j, -0.5183+0.1336j, -0.4856-0.5797j, -0.4856+0.5797j,
    -0.4333-0.3168j, -0.4333+0.3168j, -0.3644-0.8340j, -0.3644+0.8340j,
    -0.3346-0.5916j, -0.3346+0.5916j, -0.3092+0.0000j, -0.2892-0.4026j,
    -0.2892+0.4026j, -0.2802-0.1362j, -0.2802+0.1362j, -0.2289-0.7007j,
    -0.2289+0.7007j, -0.1552-0.7070j, -0.1552+0.7070j, -0.1430-0.0845j,
    -0.1430+0.0845j, -0.1130-0.4917j, -0.1130+0.4917j, -0.0934-0.9435j,
    -0.0934+0.9435j, -0.0794-0.2343j, -0.0794+0.2343j, -0.0644-0.4264j,
    -0.0644+0.4264j, -0.0114+0.0000j, 0.0414+0.0000j, 0.0491-0.8323j,
    0.0491+0.8323j, 0.0815-0.3637j, 0.0815+0.3637j, 0.0953-0.9535j,
    0.0953+0.9535j, 0.1034-0.5802j, 0.1034+0.5802j, 0.1156-0.1357j,
    0.1156+0.1357j, 0.1479-0.5334j, 0.1479+0.5334j, 0.2000-0.0698j,
    0.2000+0.0698j, 0.2283-0.7369j, 0.2283+0.7369j, 0.2763-0.5091j,
    0.2763+0.5091j, 0.3491-0.4513j, 0.3491+0.4513j, 0.3657-0.7899j,
    0.3657+0.7899j, 0.4146-0.6008j, 0.4146+0.6008j, 0.4443-0.2826j,
    0.4443+0.2826j, 0.4914-0.6440j, 0.4914+0.6440j, 0.5768-0.4163j,
    0.5768+0.4163j, 0.6551-0.1678j, 0.6551+0.1678j, 0.6814-0.7291j,
    0.6814+0.7291j, 0.7049-0.4506j, 0.7049+0.4506j, 0.7167-0.2930j,
    0.7167+0.2930j, 0.8096-0.1613j, 0.8096+0.1613j, 0.8184-0.4973j,
    0.8184+0.4973j, 0.8730-0.0546j, 0.8730+0.0546j,
])
nu_in = 1 / (lam_in - sigma)
nu_out = 1 / (lam_out - sigma)

fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(8, 4.4), layout='constrained')

ax0.plot(lam_out.real, lam_out.imag, 'o', ms=4, color='0.6',
         label='other eigenvalues')
ax0.plot(lam_in.real, lam_in.imag, 'o', ms=7, color='C1', mec='w',
         label='5 eigenvalues nearest $\\sigma$')
ax0.plot(sigma, 0, 'k+', ms=8, mew=1.2)
ax0.annotate('$\\sigma$', (sigma, 0), xytext=(sigma + 0.3, 0.35),
             arrowprops={'arrowstyle': '-', 'lw': 0.8, 'shrinkB': 4})
ax0.add_patch(plt.Circle((sigma, 0), r, fill=False, lw=1))
ax0.set_title('$\\lambda$, eigenvalues of $A$')

ax1.plot(nu_out.real, nu_out.imag, 'o', ms=4, color='0.6')
ax1.plot(nu_in.real, nu_in.imag, 'o', ms=7, color='C1', mec='w')
ax1.add_patch(plt.Circle((0, 0), 1 / r, fill=False, lw=1))
ax1.set_title('$\\nu = 1/(\\lambda - \\sigma)$')

for ax in (ax0, ax1):
    ax.set_aspect('equal', adjustable='datalim')
    ax.set_xlabel('real part')
    ax.grid(True, color='0.9')
ax0.set_ylabel('imaginary part')
fig.legend(loc='outside lower center', ncols=2, frameon=False)

plt.show()
