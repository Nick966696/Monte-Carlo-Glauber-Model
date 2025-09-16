import Glauber_MC as gmc
import numpy as np

progress = 0
while True:
    b = gmc.get_imp_para(gmc.R)
    nuc1 = list(gmc.nucleus_gen(gmc.N, [b / 2, 0, 0]))
    nuc2 = list(gmc.nucleus_gen(gmc.N, [-b / 2, 0, 0]))
    coll = gmc.check_coll(nuc1[0], nuc2[0])
    if coll[0]:
        x_lst = np.array(list(map(lambda x: x[0], coll[2])) + list(map(lambda x: x[0], coll[3])))
        y_lst = np.array(list(map(lambda x: x[1], coll[2])) + list(map(lambda x: x[1], coll[3])))
        r, theta, epsilon_2, epsilon_3, _ = gmc.to_polar(x_lst, y_lst)
        if coll[0] > 2 and coll[1] > 3:
            print(f'{b},{coll[0]},{coll[1]},{epsilon_2},{epsilon_3}', file=open('outputs.csv', 'a'),
                  sep='\n')
    else:
        continue
    progress += 1
    print(progress)
