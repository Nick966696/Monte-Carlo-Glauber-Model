import numpy as np
import matplotlib.pyplot as plt
import math

# parameters
R = 6.62  # nuclei radius
N = 208  # number of nucleons in one ^208Pb
rho_0 = N / (np.pi * R ** 3 * 4 / 3)  # nuclear density
a = 0.546  # skin depth
line = np.linspace(0, 15, 50000)  # generate a list of numbers which the function can choose from
j = 0.5  # separation of radius for each take of volume in calculation of density
k = 100
r_lst = []
nuc_nuc_imp_par = 72
diameter = np.sqrt(nuc_nuc_imp_par / (10 * np.pi))
color_dict = {i: '#' + f'{i * 2:X}' * 6 for i in range(8)}
"""
@k = iteration count, special thanks to Junlong Huang, who figured this number of iteration produces
good data set.
"""


# Constructing the distribution
def rho(r, density=rho_0):
    """
    equation 1, the fermi distribution density function;
    :param r: array
    :param density: float/int, a number of density
    :return: the density function as equation 1
    """
    return density * 1 / (1 + np.exp((r - R) / a))


def dist(r):
    """
    The fermi distribution, induction process refer to the group chat (handwriting part on Mon, Jun 27)
    :parameter r: a numpy line space
    :return: the Fermi distribution;
    """
    return rho(r) * 4 * np.pi * r ** 2


p = dist(line) / (221.9602281 * 50000 / 15)  # probability of nucleon appearing at every radius


# Generate random data points:
def single_nucleon_gen(center=None):
    """
    :param center: list containing the cartesian coordinate of the nucleus
    :return: [x,y,z]: a list of three coordinate
    """
    if center is None:
        center = [0, 0, 0]
    az = np.random.rand() * 2 * np.pi  # azimuthal angle
    el = np.arccos(2 * np.random.rand() - 1)  # angle of elevation
    r = np.random.choice(line, p=p)  # radius according to the distribution
    # function to generate a single nucleon
    # @[x,y,z] a list that contains x,y,z as arrays
    x = np.cos(az) * np.sin(el) * r
    y = np.sin(az) * np.sin(el) * r
    z = np.cos(el) * r
    return [x + center[0], y + center[1], z + center[2]]


# Generate random multiple data points:
def nucleus_gen(num_of_nuc, center_of_nucleus=None):
    """"
    :param num_of_nuc: total number of nucleons;
    :param center_of_nucleus: list containing the cartesian coordinate of the nucleus
    :return:
    x_lst, y_lst,z_lst: coordinates
    r_lst: distance between particles
    """
    if center_of_nucleus is None:
        center_of_nucleus = [0, 0, 0]
    name_of_particle = []
    while len(name_of_particle) - num_of_nuc:
        pt = single_nucleon_gen(center_of_nucleus)
        for i in range(len(name_of_particle)):
            if np.sqrt(pow(name_of_particle[i][0] - pt[0], 2) + pow(name_of_particle[i][1] - pt[1], 2) +
                       pow(name_of_particle[i][2] - pt[2], 2)) < 0.4:
                break
        else:
            name_of_particle.append(pt)
    x_lst = list(map(lambda t: t[0], name_of_particle))
    y_lst = list(map(lambda t: t[1], name_of_particle))
    z_lst = list(map(lambda t: t[2], name_of_particle))
    r_lst.extend(list(np.sqrt((x_lst[i] - center_of_nucleus[0]) ** 2 + (y_lst[i] - center_of_nucleus[1]) ** 2 +
                              (z_lst[i] - center_of_nucleus[2]) ** 2) for i in range(len(x_lst))))
    return name_of_particle, x_lst, y_lst, z_lst


def check_coll(nucleus1, nucleus2):
    """
    :param nucleus1: list of nucleons in the first nucleus in cartesian coordinates
    :param nucleus2: list of nucleons in the second nucleus in cartesian coordinates
    :return:
    n_part: number of participating nucleon
    n_coll: number of collision
    part_lst: a list of coordinates of participating nucleon
    """
    part_lst_1 = []
    part_lst_2 = []
    n_coll = 0
    nucleus1 = list(map(lambda x: x + [0], nucleus1))  # add a number to the nucleons to count collision number
    nucleus2 = list(map(lambda x: x + [0], nucleus2))
    for m in range(len(nucleus1)):
        for n in range(len(nucleus2)):
            if (nucleus1[m][0] - nucleus2[n][0]) ** 2 + (nucleus1[m][1] - nucleus2[n][1]) ** 2 < diameter ** 2:
                nucleus1[m][3] += 1  # add one to the counter if colliding
                nucleus2[n][3] += 1
    for m in range(len(nucleus1)):
        if nucleus1[m][3]:
            n_coll += nucleus1[m][3]
            part_lst_1.append(nucleus1[m][:3])
    for m in range(len(nucleus2)):
        if nucleus2[m][3]:
            n_coll += nucleus2[m][3]
            part_lst_2.append(nucleus2[m][:3])
    n_part = len(part_lst_1) + len(part_lst_2)
    return [n_part, n_coll, part_lst_1, part_lst_2]


def get_imp_para(r_n):
    """
    :param r_n: radius of the nuclei
    :return: impact parameter
    """
    x = 2 * r_n * (np.random.rand() - 1)
    y = 2 * r_n * (np.random.rand() - 1)
    r = np.sqrt(x * x + y * y)
    return r


def radius_to_density(radius_lst):
    """
    radius to event/density, only used in the fermi distribution comparison part.
    :param radius_lst: list of distance to other points
    :return: rs, rn: two lists
    """
    rs = [[] for _ in range(int(15 / j))]
    for entry in radius_lst:
        rs[int(entry * 1 / j)].append(entry)
    rn = []
    for i in range(len(rs)):
        rn.append(len(rs[i]) / (4 / 3 * np.pi * (j * i + j) ** 3 - 4 / 3 * np.pi * (j * i) ** 3))
    return rs, rn


# function for scatter plot
def plot_scatter(data1, data2, edgecolor, xlabel, ylabel, center=None, collide=False):
    """
    :param data1: x-axis data
    :param data2: y-axis data
    :param edgecolor: edgecolor, a string
    :param xlabel: label of list name, string
    :param ylabel: label of list name, string
    :param center: center of the nucleus
    :param collide: True if particle included in collision, else False
    :return:
    """
    if center is None:
        center = [0, 0, 0]
    line_style = ':' if collide is False else None
    for n1 in range(len(data1)):
        circle = plt.Circle((data1[n1], data2[n1]), diameter / 2, fc='none', ec=f'{edgecolor}', linestyle=line_style)
        plt.gca().add_patch(circle)
    plt.axis('scaled')
    if type(center) == list:
        circle = plt.Circle(center[:2], R, fc='none', ec='k', linestyle=':')
        plt.gca().add_patch(circle)
    plt.xlabel(xlabel + '(fm)')
    plt.ylabel(ylabel + '(fm)')
    plt.xlim(-20, 20)
    plt.ylim(-20, 20)


def to_polar(x_lst, y_lst):
    """
    :param x_lst: list of x coordinates of nucleons
    :param y_lst: list of y coordinates of nucleons
    :return r: list of radius for polar coordinates of nucleon
    :return theta: list of angle for polar coordinates of nucleon
    :return epsilon_2: eccentricity of the nucleons
    :return epsilon_3: triangularity of the nucleons
    """
    mean_x = sum(x_lst) / len(x_lst)
    mean_y = sum(y_lst) / len(y_lst)
    x = [x_lst[i] - mean_x for i in range(len(x_lst))]
    y = [y_lst[i] - mean_y for i in range(len(y_lst))]
    polar = [(np.sqrt(x_ ** 2 + y_ ** 2), np.arctan(y_ / x_)) for x_, y_ in list(zip(x, y))]
    r = list(zip(*polar))[0]
    theta = list(zip(*polar))[1]
    epsilon_2 = np.sqrt(np.mean([m ** 2 * np.cos(2 * n) for m, n in polar]) ** 2 + np.mean(
        [m ** 2 * np.sin(2 * n) for m, n in polar]) ** 2) / np.mean([m ** 2 for m in r])
    epsilon_3 = np.sqrt(np.mean([m ** 2 * np.cos(3 * n) for m, n in polar]) ** 2 + np.mean(
        [m ** 2 * np.sin(3 * n) for m, n in polar]) ** 2) / np.mean([m ** 2 for m in r])
    psi_3 = ((math.atan2(np.mean([m ** 2 * np.cos(3 * n) for m, n in polar]), (np.mean(
        [m ** 2 * np.sin(3 * n) for m, n in polar]))))+np.pi)/3
    return r, theta, epsilon_2, epsilon_3, psi_3


def plot_square(lst, x_bin, y_bin):
    """
    :param lst: list(tuple(x,y),...)
    :param x_bin: amount of bins on x-axis
    :param y_bin: amount of bins on y-axis
    :return:
    """
    color = [[] for _ in range(int(x_bin * y_bin))]
    for x in lst:
        color[int(x[0] // (420 / x_bin) + x[1] // (1 / y_bin) * x_bin)].append(x)
    max_c = max(list(map(lambda t: len(t), color))) + 0.0001
    for i in range(len(color)):
        if len(color[i]):
            rectangle = plt.Rectangle((i % x_bin * (420 / x_bin), i // x_bin * (1 / y_bin)), 420 / x_bin, 1 / y_bin,
                                      fc=color_dict[int(len(color[i]) // (max_c / 8))])
            plt.gca().add_patch(rectangle)
    plt.xlim(0, 420)
    plt.ylim(0, 1)


def mean_scatter(lst, x_bin):
    """
    :param lst: list(tuple(x,y),...), x=int
    :param x_bin: amount of bins on x-axis
    :return: list with mean y value for each length = 415 / x_bin separation on x
    """
    lst_ecc = [[] for _ in range(x_bin)]
    for i in range(x_bin):
        for x in lst:
            lst_ecc[int((x[0] - 2) // (415 / x_bin))].append(x[1])
    lst_ecc = [np.mean(x) if len(x) != 0 else None for x in lst_ecc]
    return lst_ecc


def max_scatter(lst, x_bin, y_bin):
    """
    :param lst: lst: list(tuple(x,y),...), x=int
    :param x_bin: amount of bins on x-axis
    :param y_bin: amount of bins on y-axis
    :return: list with max amount within separation on y-axis = y_bin for each separation on x-axis = x_bin
    """
    lst_ecc = [[[] for __ in range(int(y_bin))] for _ in range(int(x_bin))]
    for x in lst:
        lst_ecc[int(x[0] // (420 / x_bin))][int(x[1] // (1 / y_bin))].append(x)
    lst_ecc_ = [[] for _ in range(len(lst_ecc))]
    for i in range(len(lst_ecc)):
        for x in lst_ecc[i]:
            lst_ecc_[i].append(len(x))
    lst_ecc = []
    for i in range(len(lst_ecc_)):
        _max = max(lst_ecc_[i])
        lst_ecc.append(lst_ecc_[i].index(_max) * 1 / y_bin)
        n = 1
        while n:
            try:
                lst_ecc_[i].remove(_max)
                lst_ecc[i] = (lst_ecc[i] * n + lst_ecc_[i].index(_max) * 1 / y_bin) / (n + 1)
                n += 1
            except ValueError:
                break
    return lst_ecc

# generate one particle to check if the result is good:
# b_lst = []
# n_part_lst = []
# n_coll_lst = []
# for _ in range(k):
#     b = get_imp_para(R)
#     nuc1 = nucleus_gen(N, [b / 2, 0, 0])
#     nuc2 = nucleus_gen(N, [-b / 2, 0, 0])
#     coll = check_coll(nuc1[0], nuc2[0])
#     if coll[0]:
#         b_lst.append(b)
#         n_part_lst.append(coll[0])
#         n_coll_lst.append(coll[1])
#         # print(f'{b},{coll[0]},{coll[1]}', file=open('outputs.csv', 'a'), sep='\n')
#     else:
#         continue
#     print(_)
#
# print(pd.read_csv('outputs.csv'))
# plt.figure()
# plt.subplot(1, 3, 1)
# plt.hist(b_lst, density=True)
# plt.grid(True)
# plt.subplot(1, 3, 2)
# plt.hist(n_part_lst, bins=50)
# plt.yscale('log')
# plt.grid(True)
# plt.subplot(1, 3, 3)
# plt.hist(n_coll_lst, bins=50)
# plt.yscale('log')
# plt.grid(True)
# plt.show()
#
# # # plot the graph for histogram check, the density check, and the produced graph
# # plt.figure(figsize=(20, 10))
# # # histogram part:
# # plt.subplot(1, 2, 1)
# # plt.hist(r_lst, bins=15, range=(0, 15))
# # plt.plot(line, dist(line) * N * k / 221.9644455)
# # plt.xlabel('radius(fm)')
# # plt.ylabel('number')
# #
# # # Fermi Distribution comparison
# # plt.subplot(1, 2, 2)
# # plt.plot(line, rho(line))
# # rs_1, rn_1 = radius_to_density(r_lst)
# # plt.plot([j * i + j / 2 for i in range(len(rn_1))], list(map(lambda x: x / k, rn_1)))
# # plt.xlabel('radius(fm)')
# # plt.ylabel('density(fm^-3)')
# # plt.show()
#
# # scattered graph
# plt.figure()
# imp_para = 8
# particle_1, x_lst_1, y_lst_1, z_lst_1 = nucleus_gen(N, [imp_para / 2, 0, 0])
# particle_2, x_lst_2, y_lst_2, z_lst_2 = nucleus_gen(N, [-imp_para / 2, 0, 0])
# collision = check_coll(particle_1, particle_2)
# print(collision[:2])
# # xy plane
# # plt.subplot(1, 3, 1)
# plot_scatter(x_lst_1, y_lst_1, 'b', 'x', 'y', center=[imp_para / 2, 0, 0])
# plot_scatter(x_lst_2, y_lst_2, 'r', 'x', 'y', center=[-imp_para / 2, 0, 0])
# plot_scatter(list(map(lambda x: x[0], collision[2])), list(map(lambda x: x[1], collision[2])), 'b', 'x', 'y',
#              center=False, collide=True)
# plot_scatter(list(map(lambda x: x[0], collision[3])), list(map(lambda x: x[1], collision[3])), 'r', 'x', 'y',
#              center=False, collide=True)
#
# # # xz plane
# # plt.subplot(1, 3, 2)
# # plot_scatter(x_lst_1, z_lst_1, 'b', 'x', 'z')
# #
# # # yz plane
# # plt.subplot(1, 3, 3)
# # plot_scatter(y_lst_1, z_lst_1, 'b', 'y', 'z')
# plt.show()
