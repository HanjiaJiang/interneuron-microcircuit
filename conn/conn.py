import os, json
import numpy as np
from scipy import integrate
import multiprocessing as mp
np.set_printoptions(precision=4, suppress=True)

class IntegConn:
    """The class for connectivity integration."""

    def __init__(self, exp_file, bbp_file, populations, precision=1e-2, model_radius=None, label=None): # 1e-2
        self.exp_file = exp_file
        self.precision = precision
        self.populations = populations
        self.debug = {"raw_prob": "", "d_max": "", "integrate": "", "read_integrated": ""}
        self.cpu_count = mp.cpu_count()
        self.label = label if isinstance(label, str) else "test"
        os.system(f"mkdir -p {self.label}")

        # Conn map caches
        len_pop = len(self.populations)
        self.conn_exp = np.zeros((len_pop, len_pop))
        self.conn_zero = np.zeros((len_pop, len_pop))
        self.conn_model = np.zeros((len_pop, len_pop))

        # Dimensions
        self.R_bbp = 210.0
        self.dimensions = {
            # area ~= 0.06 mm^2 (Petersen, 2019, Nat. Rev. Neurosci.)
            "radius": np.sqrt(60000.0 / np.pi),  # ~= 138.19 um.
            # layer thickness (Lefort, Petersen, 2009, Neuron)
            "heights": {
                "L23": (736.0, 1026.0),
                "L4": (566.0, 736.0),
                "L5": (264.0, 566),
                "L6": (0.0, 264.0),
            },
        }
        # replace radius if given
        if isinstance(model_radius, float):
            self.dimensions["radius"] = model_radius
            print(f"Model radius: {model_radius:.2f} micrometer")

        # Get raw data
        # BBP data
        self.conn_bbp = np.loadtxt(bbp_file, delimiter=",")
        # experimental data
        with open(exp_file, "r") as h:
            self.exp_dict = json.load(h)

        # Calculate connection probability (according to connected/total)
        # and get average d_max of all projections in the experimental data
        d_maxs = {}
        for key, value in self.exp_dict.items():
            # d_max (maximum distance)
            if isinstance(value["d_max"], float):
                # Use update() to avoid repeating
                d_maxs.update({key.split("-")[0]: value["d_max"]})
            # probability
            try:
                self.exp_dict[key]["prob"] = np.sum(value["connected"]) / np.sum(value["total"])
                # debug
                conn_str = f"{value['source']}=>{value['target']}:"
                tmp_str = f"{conn_str} ({value['connected']})/({value['total']})={self.exp_dict[key]['prob']}\n"
                self.debug["raw_prob"] += tmp_str
            except:
                print(f"{key} has no data of connected/total pair numbers; probability instead!")
                pass
        self.d_max_avg = np.mean(list(d_maxs.values()))
        # debug
        self.debug["d_max"] += f"d_max={d_maxs}\n"
        self.debug["d_max"] += f"d_max_avg={self.d_max_avg}\n"

    def get_heights(self, pre, post):
        """Return base and top of pre and post layer."""
        heights = self.dimensions["heights"]
        pre_hs = heights[self.populations[pre].split("_")[0]]
        post_hs = heights[self.populations[post].split("_")[0]]
        return pre_hs[0], pre_hs[1], post_hs[0], post_hs[1]

    def read_integrated(self, pre_name, post_name, return_dict):
        """Read integrated connection probability of a projection."""
        # caches for zero-distance p
        # flag for "exp data found"
        p_0_s, exp_flag = [], False
        # for debug
        sums_raw, probs = [], []
        # integrated sum of model
        sum_model = return_dict[self.keygen("model", pre_name, post_name)]
        # get exp data
        for item, data in self.exp_dict.items():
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
                    print(f"bug: {pre_name} to {post_name} sum <= 0")
        # get bbp data if else
        if exp_flag == False:
            sum_raw = return_dict[self.keygen("BBP", pre_name, post_name)]
            idx_pre, idx_post = self.populations.index(pre_name), self.populations.index(post_name)
            if sum_raw > 0.0:
                p_0_s.append(self.conn_bbp[idx_post, idx_pre] / sum_raw)
                sums_raw.append(sum_raw)
                probs.append(self.conn_bbp[idx_post, idx_pre])
            else:
                print(f"bug: {pre_name} to {post_name} sum <= 0")
        # get average p_0
        if len(p_0_s) > 0:
            p_0 = np.mean(p_0_s)
        else:
            p_0 = 0.0
            print("bug: p_0 no data")
        # get p of model
        p_model = p_0 * sum_model
        tmp_str = f"{pre_name}=>{post_name}:\n  sum_model={sum_model}\n"
        tmp_str += f"  sums_raw={sums_raw}\n  probs_raw={probs}\n"
        tmp_str += f"  (p_0_s, p_0)=({p_0_s}, {p_0})\n  p_model={p_model}\n"
        # debug
        self.debug["read_integrated"] += tmp_str
        return p_0, p_model

    def integrate_conn(self, extrapolate=True):
        """The main function for integration."""
        def chunks(l, n):
            for i in range(0, len(l), n):
                yield l[i : i + n]

        # integration
        R_model = self.dimensions["radius"]
        if extrapolate is True:
            procs, return_dict = [], mp.Manager().dict()
            for i, pre_name in enumerate(self.populations):
                for j, post_name in enumerate(self.populations):
                    pre_base, pre_top, post_base, post_top = self.get_heights(i, j)
                    R, data_source = 0.0, ""
                    # exp
                    exp_flag = False
                    for item, data in self.exp_dict.items():
                        if (
                            self.populations[i] == data["source"]
                            and self.populations[j] == data["target"]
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
                    tmp_str = f"{pre_name}=>{post_name}:\n"
                    tmp_str += f" data_source={data_source}\n"
                    tmp_str += f"  R={R:.2f}, R_model={R_model:.2f}\n"
                    tmp_str += f"  pre_base={pre_base:.0f}, pre_top={pre_top:.0f}\n"
                    tmp_str += f"  post_base={post_base:.0f}, post_top={post_top:.0f}"
                    # print(tmp_str)
                    self.debug["integrate"] += tmp_str + "\n"

            # Divide to chunks to avoid jamming
            for chunk in chunks(procs, self.cpu_count):
                for proc in chunk:
                    proc.start()
                for proc in chunk:
                    proc.join()

        # fill results
        for i, pre_name in enumerate(self.populations):
            for j, post_name in enumerate(self.populations):
                conns = []
                for item, data in self.exp_dict.items():
                    if (
                        self.populations[i] == data["source"]
                        and self.populations[j] == data["target"]
                    ):
                        conns.append(data["prob"])
                self.conn_exp[j, i] = np.mean(conns) if len(conns) > 0 else 0.0
                if extrapolate is True:
                    p_0, p_model = self.read_integrated(pre_name, post_name, return_dict)
                    self.conn_zero[j, i] = p_0
                    self.conn_model[j, i] = p_model
                else:
                    # not using
                    self.conn_model[j, i] = (
                        np.mean(conns) if len(conns) > 0 else self.conn_bbp[j, i]
                    )

        # print results
        print(f"raw exp conn. = \n{self.conn_exp}")
        print(f"raw bbp conn. = \n{self.conn_bbp}")
        print(f"p0 conn. = \n{self.conn_zero}")
        print(f"model conn. = \n{self.conn_model}")

        # dump to file
        np.savetxt(f"{self.label}/conn_exp_{self.label}.csv", self.conn_exp, fmt="%.4f", delimiter=",")
        np.savetxt(f"{self.label}/conn_bbp_{self.label}.csv", self.conn_bbp, fmt="%.4f", delimiter=",")
        np.savetxt(f"{self.label}/conn_zero_{self.label}.csv", self.conn_zero, fmt="%.4f", delimiter=",")
        np.savetxt(f"{self.label}/conn_model_{self.label}.csv", self.conn_model, fmt="%.4f", delimiter=",")
        np.savetxt(f"conn_model_{self.label}.csv", self.conn_model, fmt="%.4f", delimiter=",")
        return self.conn_model

    def keygen(self, data_source, pre_name, post_name):
        """Generate keys according to given data source and pre and postsynaptic names."""
        return data_source + "/" + pre_name + "/" + post_name

    def get_lambda(self, pre_name):
        """Length constant."""
        return 208.3 if "Exc" in pre_name else 123.9

    def integrate_sphere(self, data_source, R, pre_name, post_name, return_dict):
        """Integrate connectivity over a sphere."""
        proc = os.getpid()
        print(f"sphere proc {proc}: {pre_name}=>{post_name} started")
        lmbda = self.get_lambda(pre_name)
        integrated = integrate.nquad(
            self.sphere,
            ranges=[[0, R], [0, R], [0, np.pi]],
            args=[R, lmbda],
            opts={"epsrel": self.precision},
        )[0]
        return_dict[self.keygen(data_source, pre_name, post_name)] = integrated
        tmp_str = f"sphere proc {proc}: "
        tmp_str += f"{pre_name}=>{post_name}, data_source={data_source}, "
        tmp_str += f"R={R:.2f}, integrated={integrated}"
        print(tmp_str)
        self.debug['integrate'] += tmp_str + '\n'

    def sphere(self, r1, r2, alpha, R, lmbda):
        """Integration function for a sphere."""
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
        """Integrate connectivity over a disc."""
        proc = os.getpid()
        print(f"disc proc {proc}: {pre_name}=>{post_name} started")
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
        tmp_str = f"disc proc {proc}: "
        tmp_str += f"{pre_name}=>{post_name}, base={pre_base:.0f}=>{post_base:.0f},"
        tmp_str += f" data_source={data_source}, R={R:.2f}, integrated={f}"
        print(tmp_str)
        self.debug['integrate'] += tmp_str + '\n'

    def disc_exp(self, r1, r2, phi, z1, z2, phi_max, lmbda):
        """Integration function for a disc (exponential decay part)."""
        dist = np.sqrt(r1**2 - 2 * r1 * r2 * np.cos(phi) + r2**2 + (z2 - z1) ** 2)
        return 2 * r1 * r2 * (phi_max - phi) * np.exp(-dist / lmbda)

    def disc_vol(self, r1, r2, phi, z1, z2, phi_max):
        """Integration function for a disc (radius part)."""
        return 2 * r1 * r2 * (phi_max - phi)

    def save_debug(self):
        """Save debug contents of connectivity integration."""
        with open(f"{self.label}/raw_{self.label}.json", "w") as f:
            json.dump(self.exp_dict, f, indent=2, sort_keys=True)
            f.close()
        for key, value in self.debug.items():
            with open(f"{self.label}/debug_{key}_{self.label}.txt", "w") as f:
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
