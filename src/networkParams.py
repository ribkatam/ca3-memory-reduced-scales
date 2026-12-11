"""Large-scale CA3 neuron and connection parameters of Kopsick et al. (2024) (getCA3FullScaleNew)
and the network scaling function scaleNet.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
scaleNet: code by Joseph A. Kilgore (Kilgore et al., 2026), included unchanged with his permission.
"""

def getCA3FullScaleNew():
 
    groupInfo = {}

    groupInfo[0] = {'nType':'Pyramidal',
                    'ei':'e',
                    'pop':75377,
                    'backI':0.0, 'refractory':1,
                    'k':1.54, 'a':0.008, 'b':-35.78, 'd':235.0, 'C':102.0,
                    'Vr':-63.12, 'Vt':-23.96, 'Vmin':-38.70, 'Vpeak':36.40}

    groupInfo[1] = {'nType':'Axo-axonic',
                    'ei':'i',
                    'pop':1482,
                    'backI':0.0, 'refractory':1,
                    'k':3.96146287759279, 'a':0.00463860807187154, 'b':8.68364493653417, 'd':15.0, 'C':165.0,
                    'Vr':-57.099782869594, 'Vt':-51.7187562820223, 'Vmin':-73.9685042125372, 'Vpeak':27.7986355932787}

    groupInfo[2] = {'nType':'Basket',
                    'ei':'i',
                    'pop':115,
                    'backI':0.0, 'refractory':1,
                    'k':0.9951729, 'a':0.003846186, 'b':9.2642765, 'd':-6.0, 'C':45.0,
                    'Vr':-57.506126, 'Vt':-23.378766, 'Vmin':-47.555661, 'Vpeak':18.454934}


    groupInfo[3] = {'nType':'Basket_CCK+',
                    'ei':'i',
                    'pop':168,
                    'backI':0.0, 'refractory':1,
                    'k':0.583005186, 'a':0.00574483, 'b':-1.244845715, 'd':54.0, 'C':135.0,
                    'Vr':-58.99667734, 'Vt':-39.39832097, 'Vmin':-42.7711851, 'Vpeak':18.27458854}

    groupInfo[4] = {'nType':'Bistratified',
                    'ei':'i',
                    'pop':2281,
                    'backI':0.0, 'refractory':1,
                    'k':3.935030495, 'a':0.001952449, 'b':16.57957046, 'd':19.0, 'C':107.0,
                    'Vr':-64.67262808, 'Vt':-58.74397154, 'Vmin':-59.70326258, 'Vpeak':-9.928793958}

    groupInfo[5] = {'nType':'Ivy',
                    'ei':'i',
                    'pop':1459,
                    'backI':0.0, 'refractory':1,
                    'k':1.91603822942046, 'a':0.009151158130158, 'b':1.90833702318966, 'd':45.0, 'C':364.0,
                    'Vr':-70.4345135750261, 'Vt':-40.8589263758355, 'Vmin':-53.3998503336009, 'Vpeak':-6.91973671560226}

    groupInfo[6] = {'nType':'MFA_ORDEN',
                    'ei':'i',
                    'pop':562,
                    'backI':0.0, 'refractory':1,
                    'k':1.37980713457205, 'a':0.00783805979364104, 'b':12.9332855397722, 'd':0.0, 'C':209.0,
                    'Vr':-57.076423571379, 'Vt':-39.1020427841762, 'Vmin':-40.6806648852695, 'Vpeak':16.3132681887705}

    groupInfo[7] = {'nType':'QuadD-LM',
                    'ei':'i',
                    'pop':2609,
                    'backI':0.0, 'refractory':1,
                    'k':1.77600861583782, 'a':0.00584332072216318, 'b':-3.44873648365723, 'd':52.0, 'C':186.0,
                    'Vr':-73.4821116922868, 'Vt':-54.9369058996129, 'Vmin':-64.4037157222031, 'Vpeak':7.06631328236041}

    connInfo = {}
    
    connInfo[(0,0)]={'g':0.625, 'cond':0.553062478, 'delay':1, 'prob':0.0250664662231983, 'range_low':0.0, 'range_med':0.625, 'range_high':21.8181818181818}
    connInfo[(0,1)]={'g':0.75,  'cond':0.932621138, 'delay':1, 'prob':0.0148205394733136, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(0,2)]={'g':0.75,  'cond':1.172460639, 'delay':1, 'prob':0.0197417562762975, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(0,3)]={'g':0.75,  'cond':0.847532877, 'delay':1, 'prob':0.0172994236281402, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(0,4)]={'g':0.75,  'cond':0.883682094, 'delay':1, 'prob':0.015857085924813,  'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(0,5)]={'g':0.75,  'cond':1.314331038, 'delay':1, 'prob':0.0251567907913944, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(0,6)]={'g':0.75,  'cond':0.88025265,  'delay':1, 'prob':0.0209934225689348, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(0,7)]={'g':0.75,  'cond':0.874424964, 'delay':1, 'prob':0.0133672243607345, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}

    connInfo[(1,0)]={'g':0.75,  'cond':1.869561088, 'delay':1, 'prob':0.02653329264895,   'range_low':0.0, 'range_med':0.75,  'range_high':2.0}

    connInfo[(2,0)]={'g':0.75,  'cond':1.572405696, 'delay':1, 'prob':0.02653329264895,   'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(2,1)]={'g':1.0,   'cond':2.02478806,  'delay':1, 'prob':0.025,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(2,2)]={'g':1.0,   'cond':3.281611994, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(2,3)]={'g':1.0,   'cond':1.686238357, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(2,4)]={'g':1.0,   'cond':1.770407646, 'delay':1, 'prob':0.025,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(2,6)]={'g':1.0,   'cond':1.808726221, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(2,7)]={'g':1.0,   'cond':1.750808378, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}

    connInfo[(3,0)]={'g':0.75,  'cond':1.306303671, 'delay':1, 'prob':0.02653329264895,   'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(3,1)]={'g':1.0,   'cond':1.493830393, 'delay':1, 'prob':0.025,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(3,2)]={'g':1.0,   'cond':1.745239175, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(3,3)]={'g':1.0,   'cond':0.965567683, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(3,4)]={'g':1.0,   'cond':1.371483576, 'delay':1, 'prob':0.025,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(3,6)]={'g':1.0,   'cond':1.355214118, 'delay':1, 'prob':0.005,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(3,7)]={'g':1.0,   'cond':1.334971075, 'delay':1, 'prob':0.025,              'range_low':0.0, 'range_med':1.0,   'range_high':2.0}

    connInfo[(4,0)]={'g':0.75,  'cond':1.431148109, 'delay':1, 'prob':0.0137184476907335, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(4,1)]={'g':1.0,   'cond':1.655173699, 'delay':1, 'prob':0.00659307293350001,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(4,2)]={'g':1.0,   'cond':1.99431849,  'delay':1, 'prob':0.00926382440444106,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(4,3)]={'g':1.0,   'cond':1.442647868, 'delay':1, 'prob':0.00431732093529376,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(4,4)]={'g':1.0,   'cond':1.547036443, 'delay':1, 'prob':0.0325785208207766, 'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(4,5)]={'g':1.0,   'cond':2.061179756, 'delay':1, 'prob':0.00385580973430123,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(4,6)]={'g':1.0,   'cond':1.567727407, 'delay':1, 'prob':0.00862472688778918,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(4,7)]={'g':1.0,   'cond':1.490477376, 'delay':1, 'prob':0.00775423637622817,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}

    connInfo[(5,0)]={'g':0.75,  'cond':1.540661646, 'delay':1, 'prob':0.0136019039233742, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(5,1)]={'g':1.0,   'cond':1.758382851, 'delay':1, 'prob':0.00424634524060682,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(5,2)]={'g':1.0,   'cond':2.111359644, 'delay':1, 'prob':0.01630061706868392,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(5,3)]={'g':1.0,   'cond':1.54009769,  'delay':1, 'prob':0.01074227854060683,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(5,4)]={'g':1.0,   'cond':1.660111909, 'delay':1, 'prob':0.01703156100118382,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(5,5)]={'g':1.0,   'cond':2.142741525, 'delay':1, 'prob':0.00375271870052702,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(5,6)]={'g':1.0,   'cond':1.687214907, 'delay':1, 'prob':0.0169285421706311, 'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(5,7)]={'g':1.0,   'cond':1.567261924, 'delay':1, 'prob':0.00198176910683873,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}

    connInfo[(6,0)]={'g':0.75,  'cond':1.360315289, 'delay':1, 'prob':0.00634336585863646,'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(6,1)]={'g':1.0,   'cond':1.628518636, 'delay':1, 'prob':0.00437941786544469,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(6,2)]={'g':1.0,   'cond':1.972333716, 'delay':1, 'prob':0.0072882240621001, 'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(6,3)]={'g':1.0,   'cond':1.415044453, 'delay':1, 'prob':0.00526662735486614,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(6,4)]={'g':1.0,   'cond':1.536494845, 'delay':1, 'prob':0.00480204193183194,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(6,5)]={'g':1.0,   'cond':2.081976802, 'delay':1, 'prob':0.00267981747242981,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(6,6)]={'g':1.0,   'cond':1.552656079, 'delay':1, 'prob':0.00210548528014741,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(6,7)]={'g':1.0,   'cond':1.471995564, 'delay':1, 'prob':0.00375566003798539,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}

    connInfo[(7,0)]={'g':0.75,  'cond':1.183249644, 'delay':1, 'prob':0.0723352573932687, 'range_low':0.0, 'range_med':0.75,  'range_high':2.0}
    connInfo[(7,1)]={'g':1.0,   'cond':1.473054473, 'delay':1, 'prob':0.00529496670795314,'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(7,2)]={'g':1.0,   'cond':1.815288206, 'delay':1, 'prob':0.0667209642727206, 'range_low':0.0, 'range_med':1.0,   'range_high':2.0}
    connInfo[(7,3)]={'g':1.0,   'cond':1.308152788, 'delay':1, 'prob':0.0495724663599669, 'range_low':0.0, 'range_med':1.0,   'range_high':2.0}


    return groupInfo, connInfo


def scaleNet(groupInfo, connInfo, scaleFactor):
    """This will use a log domain scaling factor that is biologically"""

    synapses = {}
    summedConductance = {}
    print(f"Conn (pre,post):\tprob\tpre\tpost")
    for (pre,post) in connInfo.keys():
        print(f"CONN ({pre},{post}):\t{connInfo[(pre,post)]['prob']:0.4f}\t{groupInfo[pre]['pop']}\t{groupInfo[post]['pop']}")

        synapses[(pre,post)] = connInfo[(pre,post)]['prob'] * groupInfo[pre]['pop'] * groupInfo[post]['pop']
        summedConductance[(pre,post)] = synapses[(pre,post)] *connInfo[(pre,post)]['g']
        synapses[(pre,post)] *= scaleFactor

    for g in groupInfo.keys():
        groupInfo[g]['pop'] *= scaleFactor ** (2/3)
        groupInfo[g]['pop'] = int(groupInfo[g]['pop'])
        if groupInfo[g]['pop']<1:
            groupInfo[g]['pop']=1
        

    for (pre,post) in connInfo.keys():
        connProb = synapses[(pre,post)] / (groupInfo[pre]['pop'] * groupInfo[post]['pop'])
        minProb = 1 / (groupInfo[pre]['pop'] * groupInfo[post]['pop'])

        connG = summedConductance[(pre,post)] / synapses[(pre,post)]
        connInfo[(pre,post)]['prob'] = max(minProb,connProb)
        connInfo[(pre,post)]['g'] = connG

    return groupInfo, connInfo
