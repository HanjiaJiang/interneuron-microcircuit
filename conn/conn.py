# For S1 model only (HJ)
# To renew the connection probability from file
import os, json
import numpy as np
from scipy import integrate
import multiprocessing as mp


class RenewConn:
    def __init__(self, date, populations, precision=1e-2):
        self.date = date
        self.precision = precision
        self.pops = populations
        self.debug = {"raw_prob": "", "d_max": "", "integrate": "", "get_conn": ""}
        self.cpu_count = mp.cpu_count()

        # Conn map caches
        len_pop = len(self.pops)
        self.raw_exp = np.zeros((len_pop, len_pop))
        self.conn_p0 = np.zeros((len_pop, len_pop))
        self.conn_model = np.zeros((len_pop, len_pop))

        # Dimensions
        self.R_bbp = 210.0
        self.dimensions = {
            # rat dimension data (Meyer, 2010, Cerebral Cortex)
            "rat": {
                # area ~= 0.1359 mm^2
                "radius": np.sqrt(1.359 * 1e5 / np.pi),  # ~= 207.98 um
                "heights": {
                    "L23": (1276.0, 1656.0),
                    "L4": (1013.0, 1276.0),
                    "L5": (466.0, 1013.0),
                    "L6": (0.0, 466.0),
                },
            },
            # mouse dimension data
            "mouse": {
                # area ~= 0.06 mm^2 (Petersen, 2019, Nat. Rev. Neurosci.)
                "radius": np.sqrt(60000.0 / np.pi),  # ~= 138.19 um.
                # layer thickness (Lefort, Petersen, 2009, Neuron)
                "heights": {
                    "L23": (736.0, 1026.0),
                    "L4": (566.0, 736.0),
                    "L5": (264.0, 566),
                    "L6": (0.0, 264.0),
                },
            },
        }

        # Get raw data
        self.raw_bbp = np.loadtxt("microcircuit/conn_probs/raw_bbp.csv", delimiter=",")
        with open("microcircuit/conn_probs/raw_{}.json".format(date), "r") as h:
            self.raw_dict = json.load(h)

        # Calculate probability of each connection
        # And get average d_max of all connections
        d_maxs = {}
        for key, value in self.raw_dict.items():
            # d_max
            if isinstance(value["d_max"], float):
                # Use update() to avoid repeating
                d_maxs.update({key.split("-")[0]: value["d_max"]})
            # probability
            try:
                self.raw_dict[key]["prob"] = np.sum(value["connected"]) / np.sum(
                    value["total"]
                )
                # debug
                conn_str = "{}=>{}:".format(value["source"], value["target"])
                self.debug["raw_prob"] += "{}\n  ({})/({})={}\n".format(
                    conn_str,
                    value["connected"],
                    value["total"],
                    self.raw_dict[key]["prob"],
                )
            except:
                pass
        self.d_max_avg = np.mean(list(d_maxs.values()))
        # debug
        self.debug["d_max"] += "d_max=\n{}\n".format(d_maxs)
        self.debug["d_max"] += "mean of d_max={}\n".format(self.d_max_avg)

    # return base and top of pre and post layer
    def get_heights(self, pre, post, animal):
        heights = self.dimensions[animal]["heights"]
        pre_hs = heights[self.pops[pre].split("_")[0]]
        post_hs = heights[self.pops[post].split("_")[0]]
        return pre_hs[0], pre_hs[1], post_hs[0], post_hs[1]

    # get conn. prob. of a connection
    def get_conn(self, pre_name, post_name, return_dict):
        # caches for zero-distance p
        # flag for "exp data found"
        p_0_s, exp_flag = [], False
        # for debug
        sums_raw, probs = [], []
        # integrated sum of model
        sum_model = return_dict[self.keygen("model", pre_name, post_name)]
        # get exp data
        for item, data in self.raw_dict.items():
            if pre_name == data["source"] and post_name == data["target"]:
                # flag is true if data exist
                exp_flag = True
                # integrated sum of raw data
                sum_raw = return_dict[self.keygen(item, pre_name, post_name)]
                # get p_0
                if sum_raw > 0.0:
                    p_0_s.append(data["prob"] / sum_raw)
                    sums_raw.append(sum_raw)
                    probs.append(data["prob"])
                else:
                    print("bug: {} to {} sum <= 0".format(pre_name, post_name))
        # get bbp data if else
        if exp_flag == False:
            sum_raw = return_dict[self.keygen("BBP", pre_name, post_name)]
            idx_pre, idx_post = self.pops.index(pre_name), self.pops.index(post_name)
            if sum_raw > 0.0:
                p_0_s.append(self.raw_bbp[idx_post, idx_pre] / sum_raw)
                sums_raw.append(sum_raw)
                probs.append(self.raw_bbp[idx_post, idx_pre])
            else:
                print("bug: {} to {} sum <= 0".format(pre_name, post_name))
        # get average p_0
        if len(p_0_s) > 0:
            p_0 = np.mean(p_0_s)
        else:
            p_0 = 0.0
            print("bug: p_0 no data")
        # get p of model
        p_model = p_0 * sum_model
        str1 = "{}=>{}:\n  sum_model={}\n  sums_raw={}\n  probs_raw={}\n  (p_0_s, p_0)=({}, {})\n  p_model={}\n".format(
            pre_name, post_name, sum_model, sums_raw, probs, p_0_s, p_0, p_model
        )
        self.debug["get_conn"] += str1
        return p_0, p_model

    def renew_conn(self, extrapolate=True, animal="mouse"):
        def chunks(l, n):
            for i in range(0, len(l), n):
                yield l[i : i + n]

        # integration
        R_model = self.dimensions[animal]["radius"]
        if extrapolate is True:
            procs, return_dict = [], mp.Manager().dict()
            for i, pre_name in enumerate(self.pops):
                for j, post_name in enumerate(self.pops):
                    # print('Start: {}=>{}'.format(pre_name, post_name))
                    pre_base, pre_top, post_base, post_top = self.get_heights(
                        i, j, animal
                    )
                    R, data_source = 0.0, ""
                    # exp
                    exp_flag = False
                    for item, data in self.raw_dict.items():
                        if (
                            self.pops[i] == data["source"]
                            and self.pops[j] == data["target"]
                        ):
                            data_source = item
                            exp_flag = True
                            # cylindrical, if h_max is given
                            if isinstance(data["h_max"], float):
                                R = data["h_max"] / 2
                                procs.append(
                                    mp.Process(
                                        target=self.integrate_disc,
                                        args=(
                                            data_source,
                                            R,
                                            pre_name,
                                            post_name,
                                            pre_base,
                                            pre_top,
                                            post_base,
                                            post_top,
                                            return_dict,
                                        ),
                                    )
                                )
                            # spherical
                            else:
                                if isinstance(data["d_max"], float):
                                    R = data["d_max"] / 2
                                else:
                                    R = self.d_max_avg / 2
                                # R = data['d_max']/2 if isinstance(data['d_max'], float) else self.d_max_avg/2
                                procs.append(
                                    mp.Process(
                                        target=self.integrate_sphere,
                                        args=(
                                            data_source,
                                            R,
                                            pre_name,
                                            post_name,
                                            return_dict,
                                        ),
                                    )
                                )
                    # BBP, if not exp
                    if exp_flag == False:
                        data_source = "BBP"
                        R = self.R_bbp
                        procs.append(
                            mp.Process(
                                target=self.integrate_disc,
                                args=(
                                    data_source,
                                    R,
                                    pre_name,
                                    post_name,
                                    pre_base,
                                    pre_top,
                                    post_base,
                                    post_top,
                                    return_dict,
                                ),
                            )
                        )
                    # model
                    procs.append(
                        mp.Process(
                            target=self.integrate_disc,
                            args=(
                                "model",
                                R_model,
                                pre_name,
                                post_name,
                                pre_base,
                                pre_top,
                                post_base,
                                post_top,
                                return_dict,
                            ),
                        )
                    )
                    # debug
                    str1 = "{}=>{}:\n  data_source={}\n  R={:.2f}, R_model={:.2f}\n  pre_base={:.0f}, pre_top={:.0f}\n  post_base={:.0f}, post_top={:.0f}".format(
                        pre_name,
                        post_name,
                        data_source,
                        R,
                        R_model,
                        pre_base,
                        pre_top,
                        post_base,
                        post_top,
                    )
                    self.debug["integrate"] += str1 + "\n"

            # Divide to chunks to avoid jamming
            for chunk in chunks(procs, self.cpu_count):
                for proc in chunk:
                    proc.start()
                for proc in chunk:
                    proc.join()

        # calculated values to return
        for i, pre_name in enumerate(self.pops):
            for j, post_name in enumerate(self.pops):
                conns = []
                for item, data in self.raw_dict.items():
                    if (
                        self.pops[i] == data["source"]
                        and self.pops[j] == data["target"]
                    ):
                        conns.append(data["prob"])
                self.raw_exp[j, i] = np.mean(conns) if len(conns) > 0 else 0.0
                if extrapolate is True:
                    p_0, p_model = self.get_conn(pre_name, post_name, return_dict)
                    self.conn_p0[j, i] = p_0
                    self.conn_model[j, i] = p_model
                else:
                    # not using
                    self.conn_model[j, i] = (
                        np.mean(conns) if len(conns) > 0 else self.raw_bbp[j, i]
                    )

        # print results
        print("raw exp conn. = \n{0}".format((self.raw_exp)))
        print("raw bbp conn. = \n{0}".format((self.raw_bbp)))
        print("p0 conn. = \n{0}".format(self.conn_p0))
        print("model conn. = \n{0}".format(self.conn_model))

        # dump to file
        np.savetxt(
            "microcircuit/conn_probs/p0_{}.csv".format(self.date),
            self.conn_p0,
            fmt="%.4f",
            delimiter=",",
        )
        np.savetxt(
            "microcircuit/conn_probs/conn_{}.csv".format(self.date),
            self.conn_model,
            fmt="%.4f",
            delimiter=",",
        )
        return self.conn_model

    def keygen(self, data_source, pre_name, post_name):
        return data_source + "/" + pre_name + "/" + post_name

    def get_lambda(self, pre_name):
        """Length constant."""
        return 208.3 if "Exc" in pre_name else 123.9

    def integrate_sphere(self, data_source, R, pre_name, post_name, return_dict):
        proc = os.getpid()
        print("sphere proc {}: started".format(proc))
        lmbda = self.get_lambda(pre_name)
        integrated = integrate.nquad(
            self.sphere,
            ranges=[[0, R], [0, R], [0, np.pi]],
            args=[R, lmbda],
            opts={"epsrel": self.precision},
        )[0]
        return_dict[self.keygen(data_source, pre_name, post_name)] = integrated
        str1 = "sphere proc {}: {}=>{}, data_source={}, R={:.2f}, integrated={}".format(
            proc, pre_name, post_name, data_source, R, integrated
        )
        print(str1)
        # self.debug['integrate'] += str1 + '\n'

    def sphere(self, r1, r2, alpha, R, lmbda):
        d = np.sqrt(r1**2 + r2**2 - 2 * np.cos(alpha) * r1 * r2)
        return (9 / np.pi) * (1 / R**6) * (np.exp(-d / lmbda)) * (r1**2) * (r2**2)

    def integrate_disc(
        self,
        data_source,
        R,
        pre_name,
        post_name,
        pre_base,
        pre_top,
        post_base,
        post_top,
        return_dict,
    ):
        proc = os.getpid()
        print("disc proc {}: started".format(proc))
        # integration
        lmbda = self.get_lambda(pre_name)
        f_x_vol = integrate.nquad(
            self.disc_exp,
            ranges=[
                [0, R],
                [0, R],
                [0, 2 * np.pi],
                [pre_base, pre_top],
                [post_base, post_top],
            ],
            args=[2 * np.pi, lmbda],
            opts={"epsrel": self.precision},
        )[0]

        vol = integrate.nquad(
            self.disc_vol,
            ranges=[
                [0, R],
                [0, R],
                [0, 2 * np.pi],
                [pre_base, pre_top],
                [post_base, post_top],
            ],
            args=[2 * np.pi],
            opts={"epsrel": self.precision},
        )[0]

        f = f_x_vol / vol

        return_dict[self.keygen(data_source, pre_name, post_name)] = f
        str1 = "disc proc {}: {}=>{}, base={:.0f}=>{:.0f}, data_source={}, R={:.2f}, integrated={}".format(
            proc, pre_name, post_name, pre_base, post_base, data_source, R, f
        )
        print(str1)
        # self.debug['integrate'] += str1 + '\n'

    def disc_exp(self, r1, r2, phi, z1, z2, phi_max, lmbda):
        dist = np.sqrt(r1**2 - 2 * r1 * r2 * np.cos(phi) + r2**2 + (z2 - z1) ** 2)
        return 2 * r1 * r2 * (phi_max - phi) * np.exp(-dist / lmbda)

    def disc_vol(self, r1, r2, phi, z1, z2, phi_max):
        return 2 * r1 * r2 * (phi_max - phi)

    def save_debug(self):
        """Save debug text."""
        with open("raw_dict.json", "w") as f:
            json.dump(self.raw_dict, f, indent=2, sort_keys=True)
            f.close()
        for key, value in self.debug.items():
            with open("debug_{}.txt".format(key), "w") as f:
                f.write(value)
                f.close()


# For verification
if __name__ == "__main__":
    # Parameters
    data_source = "test"
    R = np.sqrt(60000.0 / np.pi)
    pre_name, post_name = "L23_Exc", "L4_Exc"
    pre_base = 736
    pre_top = 1026
    post_base = 566
    post_top = 736

    # The original functions
    def integrate_sphere(data_source, R, pre_name, post_name, precision=1e-2):
        lmbda = 208.3 if "Exc" in pre_name else 123.9
        integrated = integrate.nquad(
            sphere,
            ranges=[[0, R], [0, R], [0, np.pi]],
            args=[R, lmbda],
            opts={"epsrel": precision},
        )[0]
        return integrated

    def sphere(r1, r2, alpha, R, lmbda):
        d = np.sqrt(r1**2 + r2**2 - 2 * np.cos(alpha) * r1 * r2)
        return (9 / np.pi) * (1 / R**6) * (np.exp(-d / lmbda)) * (r1**2) * (r2**2)

    def integrate_disc(
        data_source,
        R,
        pre_name,
        post_name,
        pre_base,
        pre_top,
        post_base,
        post_top,
        precision=1e-2,
    ):
        # integration
        lmbda = 208.3 if "Exc" in pre_name else 123.9
        f_x_vol = integrate.nquad(
            disc_exp,
            ranges=[
                [0, R],
                [0, R],
                [0, 2 * np.pi],
                [pre_base, pre_top],
                [post_base, post_top],
            ],
            args=[2 * np.pi, lmbda],
            opts={"epsrel": precision},
        )[0]
        vol = integrate.nquad(
            disc_vol,
            ranges=[
                [0, R],
                [0, R],
                [0, 2 * np.pi],
                [pre_base, pre_top],
                [post_base, post_top],
            ],
            args=[2 * np.pi],
            opts={"epsrel": precision},
        )[0]
        f = f_x_vol / vol
        return f

    def disc_exp(r1, r2, phi, z1, z2, phi_max, lmbda):
        dist = np.sqrt(r1**2 - 2 * r1 * r2 * np.cos(phi) + r2**2 + (z2 - z1) ** 2)
        return 2 * r1 * r2 * (phi_max - phi) * np.exp(-dist / lmbda)

    def disc_vol(r1, r2, phi, z1, z2, phi_max):
        return 2 * r1 * r2 * (phi_max - phi)

    # integrated_sum = integrate_sphere(data_source, R, pre_name, post_name)
    integrated_sum = integrate_disc(
        data_source, R, pre_name, post_name, pre_base, pre_top, post_base, post_top
    )
    print(integrated_sum)
