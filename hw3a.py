from NumericalMethods import GPDF, Simpson, Secant

def calculate_probability(c, mu, sigma, case):
    if case == 1:
        return Simpson(GPDF, (mu, sigma, mu - 5 * sigma, c))
    elif case == 2:
        return 1.0 - Simpson(GPDF, (mu, sigma, mu - 5 * sigma, c))
    elif case == 3:
        d = abs(c - mu)
        return Simpson(GPDF, (mu, sigma, mu - d, mu + d))
    elif case == 4:
        d = abs(c - mu)
        return 1.0 - Simpson(GPDF, (mu, sigma, mu - d, mu + d))
    else:
        raise ValueError("Invalid case selection.")

def main():
    print("--- Normal Distribution Calculator ---")
    print("1: Specify c and seek P")
    print("2: Specify P and seek c")
    mode = int(input("Select mode (1 or 2): "))

    mu = float(input("Population mean? "))
    sigma = float(input("Standard deviation? "))

    print("\nSelect the probability condition:")
    print("1: P(x < c)")
    print("2: P(x > c)")
    print("3: P(mu-(c-mu) < x < mu+(c-mu))")
    print("4: P(x < mu-(c-mu) or x > mu+(c-mu))")
    case = int(input("Select condition (1-4): "))

    if mode == 1:
        c = float(input("c value? "))
        p = calculate_probability(c, mu, sigma, case)
        print(f"\nResult: P = {p:.5f}")
        
    elif mode == 2:
        target_p = float(input("Probability value? "))
        
        def fcn(c_guess):
            return calculate_probability(c_guess, mu, sigma, case) - target_p
            
        if case in [1, 2]:
            c0 = mu - sigma
            c1 = mu + sigma
        else:
            c0 = mu + 0.1 * sigma
            c1 = mu + 1.5 * sigma
            
        c_val, iters = Secant(fcn, c0, c1, maxiter=100, xtol=1e-5)
        print(f"\nResult: c = {c_val:.5f}")
        print(f"(Found in {iters} iterations)")
        
    else:
        print("Invalid mode selected.")

if __name__ == "__main__":
    main()