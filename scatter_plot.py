# scattered graph
from matplotlib import pyplot as plt

from Glauber_MC import plot_scatter, check_coll, nucleus_gen, get_imp_para, R, N

plt.figure()
plt.figure(figsize=(10, 10))
imp_para = get_imp_para(R)
particle_1, x_lst_1, y_lst_1, z_lst_1 = nucleus_gen(N, [imp_para / 2, 0, 0])
particle_2, x_lst_2, y_lst_2, z_lst_2 = nucleus_gen(N, [-imp_para / 2, 0, 0])
collision = check_coll(particle_1, particle_2)
print(collision[:2])
# xy plane
# plt.subplot(1, 3, 1)
plot_scatter(x_lst_1, y_lst_1, 'b', 'x', 'y', center=[imp_para / 2, 0, 0])
plot_scatter(x_lst_2, y_lst_2, 'r', 'x', 'y', center=[-imp_para / 2, 0, 0])
plot_scatter(list(map(lambda x: x[0], collision[2])), list(map(lambda x: x[1], collision[2])), 'b', 'x', 'y',
             center=False, collide=True)
plot_scatter(list(map(lambda x: x[0], collision[3])), list(map(lambda x: x[1], collision[3])), 'r', 'x', 'y',
             center=False, collide=True)

# # xz plane
# plt.subplot(1, 3, 2)
# plot_scatter(x_lst_1, z_lst_1, 'b', 'x', 'z')
#
# # yz plane
# plt.subplot(1, 3, 3)
# plot_scatter(y_lst_1, z_lst_1, 'b', 'y', 'z')
plt.show()