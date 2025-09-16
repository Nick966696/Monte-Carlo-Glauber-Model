import numpy as np
from matplotlib import pyplot as plt

from Glauber_MC import nucleus_gen, N, check_coll, to_polar

b = 11.7
psi_3 = []
epsilon_3 = []
collision = []
for i in range(200):
    nuc1 = list(nucleus_gen(N, [b / 2, 0, 0]))
    nuc2 = list(nucleus_gen(N, [-b / 2, 0, 0]))
    coll = check_coll(nuc1[0], nuc2[0])
    x_lst = np.array(list(map(lambda x: x[0], coll[2])) + list(map(lambda x: x[0], coll[3])))
    y_lst = np.array(list(map(lambda x: x[1], coll[2])) + list(map(lambda x: x[1], coll[3])))
    r, theta, epsilon_2, n, m = to_polar(x_lst, y_lst)
    if 180 < coll[1] < 250:
        collision.append(coll[1])
        epsilon_3.append(n)
        psi_3.append(m)
    print(i)
plt.scatter(collision, psi_3)
plt.show()
