import numpy as np

import conn

populations = ["L23_Exc", "L23_PV", "L23_SOM", "L23_VIP", "L4_Exc", "L4_PV", "L4_SOM",
               "L5_Exc", "L5_PV", "L5_SOM", "L6_Exc", "L6_PV", "L6_SOM"]

integ_conn = conn.IntegConn("raw.json", "bbp.csv", populations, model_radius=np.sqrt(60000.0*2 / np.pi), label="Ax2")
conns = integ_conn.integrate_conn()
integ_conn.save_debug()
