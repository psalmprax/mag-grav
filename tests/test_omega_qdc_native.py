from omega.omega_qdc_native import route_native

def test_native_route_no_abstract_swap():
    for retain in (True,False):
        for degree in (True,False):
            layout,g=route_native(4,[('H',0),('CX',0,3),('T',3)],'line',retain=retain,degree_layout=degree)
            assert sorted(layout)==list(range(4))
            assert all(op!='SWAP' and (op!='CX' or abs(q[0]-q[1])==1) for op,*q in g)
