import Glauber_MC as gmc
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv('outputs.csv',low_memory=False)
df = df.dropna()
b_lst = list(df['b'])
n_part_lst = list(df['n_part'])
n_coll_lst = list(df['n_coll'])
ep2 = list(df['eccentricity'])
ep3 = list(df['triangularity'])
n_vs_ep2 = list(zip(n_part_lst, ep2))
n_vs_ep3 = list(zip(n_part_lst, ep3))
print(len(b_lst))

plt.figure()
# plt.subplot(2, 3, 1)
plt.hist(b_lst, bins=100, range=(0, 20))
plt.title('db/dN vs b')
plt.ylabel('db/dN')
plt.xlabel('impact parameter(fm)')
plt.grid(True)
plt.show()

# plt.subplot(2, 3, 2)
plt.hist(n_part_lst, bins=100, range=(0, 420))
plt.title('number of particles in collisions')
plt.ylabel('events')
plt.xlabel(r'$N_{part}$')
plt.yscale('log')
plt.grid(True)
plt.show()

# plt.subplot(2, 3, 3)
plt.hist(n_coll_lst, bins=100, range=(0, 5000))
plt.title('number of collisions')
plt.ylabel('events')
plt.xlabel(r'$N_{coll}$')
plt.yscale('log')
plt.grid(True)
plt.show()


gmc.plot_square(n_vs_ep2, 105, 50)
# color = [[] for _ in range(int(105 * 50))]
# for x in n_vs_ep2:
#     color[int(x[0] // (420 / 105) + x[1] // (1 / 50) * 105)].append(x)
# max_c = max(list(map(lambda t: len(t), color))) + 0.0001
# for i in range(len(color)):
#     if len(color[i]):
#         rectangle = plt.Rectangle((i % 105 * (420 / 105), i // 105 * (1 / 50)), 420 / 105, 1 / 50,
#                                   fc=gmc.color_dict[int(len(color[i]) // (max_c / 8))])
#         plt.gca().add_patch(rectangle)
plt.xlim(0, 420)
plt.ylim(0, 1)

x_bin = 83
x_sep = 415 / x_bin
mean_e = plt.plot(list(map(lambda x: x * x_sep + 2 + x_sep / 2, list(range(x_bin)))),
                  gmc.mean_scatter(n_vs_ep2, x_bin), zorder=10, c='b')
mode_e = plt.plot(list(map(lambda x: x * 5 + 4.5, list(range(83)))), gmc.max_scatter(n_vs_ep2, 83, 50), zorder=10,
                  c='r')
plt.xlabel(r'$N_{part}$')
plt.ylabel(r'$\epsilon_2$')
plt.title('trend of eccentricities')
plt.show()

# plt.subplot(2, 3, 5)
plt.plot(list(map(lambda x: x * x_sep + 2 + x_sep / 2, list(range(x_bin)))),
         gmc.mean_scatter(n_vs_ep3, x_bin), zorder=10, c='b')
plt.plot(list(map(lambda x: x * 5 + 4.5, list(range(83)))), gmc.max_scatter(n_vs_ep3, 83, 50), zorder=10, c='r')
gmc.plot_square(n_vs_ep3, 105, 50)
plt.xlabel(r'$N_{part}$')
plt.ylabel(r'$\epsilon_3$')
plt.title('trend of triangularities')
plt.show()
