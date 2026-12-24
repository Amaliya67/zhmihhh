# расчет выборки
from math import ceil
from scipy.stats import norm
def sample_size(p1, mde, alpha=0.05, power=0.8):
    p2 = p1 * (1 + mde) 
    z = norm.ppf(1 - alpha / 2) \
        + norm.ppf(power)
    n = z**2 * (p1*(1-p1) + p2*(1-p2)) / (p2 - p1)**2
    return ceil(n)
print(sample_size(0.3077, 0.46))

# z-тест, p-value, ДИ, SE
from math import sqrt
from scipy.stats import norm
def ab_test(x_a, n_a, x_b, n_b, alpha=0.05):
    p_a, p_b = x_a / n_a, x_b / n_b # конверсии A и B
    p = (x_a + x_b) / (n_a + n_b) # общая доля при H0
    se = sqrt(p*(1-p) * (1/n_a + 1/n_b)) # стандартная ошибка
    z = (p_b - p_a) / se # статистика
    p_value = 2 * (1 - norm.cdf(abs(z))) # двусторонний p
    se_d = sqrt(p_a*(1-p_a)/n_a + p_b*(1-p_b)/n_b)
    k = norm.ppf(1 - alpha / 2) # 1,96
    d = p_b - p_a # прирост, п. п.
    return z, p_value, (d - k*se_d, d + k*se_d), se
print(ab_test(38, 229, 51, 190))

# тест Фишера
from scipy.stats import fisher_exact, chi2_contingency
table = [[38, 229],
        [51, 190]]
odds, p_f = fisher_exact(table)
print("P-value теста Фишера:", round(p_f, 3))
chi2, p_c, *_ = chi2_contingency(
    table, correction=False)
print("Хи-квадрат:", round(chi2, 2))
print("P-value критерия хи-квадрат:", round(p_c, 3))
