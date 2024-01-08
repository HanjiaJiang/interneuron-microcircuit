import conn

populations = [
    "L23_Exc",
    "L23_PV",
    "L23_SOM",
    "L23_VIP",
    "L4_Exc",
    "L4_PV",
    "L4_SOM",
    "L5_Exc",
    "L5_PV",
    "L5_SOM",
    "L6_Exc",
    "L6_PV",
    "L6_SOM"
    ]
renew = conn.RenewConn("raw.json", "bbp.csv", populations)
conns = renew.integrate_conn()
print(conns)
