import math

def calculate_Km(m):
    numerator = math.gamma(0.5 * m + 0.5)
    denominator = math.sqrt(m * math.pi) * math.gamma(0.5 * m)
    return numerator / denominator

def t_distribution_pdf(u, m, Km):
    return Km * (1 + (u**2) / m) ** (-(m + 1) / 2)

def simpson_13_t_dist(m, Km, z, num_intervals=10000):
    lower_bound = -100.0 
    
    if z <= lower_bound:
        return 0.0
        
    h = (z - lower_bound) / num_intervals
    total = t_distribution_pdf(lower_bound, m, Km) + t_distribution_pdf(z, m, Km)
    
    odd_sum = 0
    even_sum = 0
    
    for i in range(1, num_intervals):
        u = lower_bound + i * h
        if i % 2 == 1:
            odd_sum += t_distribution_pdf(u, m, Km)
        else:
            even_sum += t_distribution_pdf(u, m, Km)
            
    total += 4 * odd_sum + 2 * even_sum
    return (h / 3) * total

def main():
    print("--- t-Distribution Probability Calculator ---")
    m = int(input("Enter the degrees of freedom (m): "))
    z = float(input("Enter the value of z: "))
    
    Km = calculate_Km(m)
    probability = simpson_13_t_dist(m, Km, z)
    
    print(f"\nResult: F({z}) = {probability:.5f}")

if __name__ == "__main__":
    main()