import numpy as np
from scipy.optimize import curve_fit

def calculate_ct(fluorescence, threshold):
    """
    Ct (threshold cycle) değerini hesapla
    
    Parameters:
    -----------
    fluorescence : list
        Floresan değerleri listesi
    threshold : float
        Eşik değeri
        
    Returns:
    --------
    float: Ct değeri (eşiğin geçildiği döngü sayısı)
    """
    for i, value in enumerate(fluorescence):
        if value >= threshold:
            # Daha hassas bir sonuç için lineer interpolasyon kullan
            if i > 0:
                prev_f = fluorescence[i-1]
                curr_f = value
                if curr_f != prev_f:  # Sıfıra bölme hatası kontrolü
                    fraction = (threshold - prev_f) / (curr_f - prev_f)
                    return i - 1 + fraction
            return float(i)
    return None  # Threshold değerine ulaşılamadı

def fit_pcr_curve(cycles, fluorescence):
    """
    PCR eğrisine 4-parametreli lojistik eğri uydur
    
    Parameters:
    -----------
    cycles : list
        Döngü sayıları
    fluorescence : list
        Floresan değerleri
        
    Returns:
    --------
    dict: Eğri parametreleri ve fit edilmiş model
    """
    # 4-parametreli lojistik fonksiyon
    def logistic_4pl(x, bottom, top, ct, slope):
        return bottom + (top - bottom) / (1 + np.exp((ct - x) * slope))
    
    # Başlangıç parametreleri tahmini
    p0 = [
        min(fluorescence),  # alt asimptot
        max(fluorescence),  # üst asimptot
        len(cycles) / 2,    # orta nokta (Ct tahmini)
        1.0                 # eğim
    ]
    
    try:
        # Eğri uydurma
        popt, pcov = curve_fit(logistic_4pl, cycles, fluorescence, p0=p0)
        bottom, top, ct, slope = popt
        
        # Fit edilmiş eğri değerleri
        fitted_curve = [logistic_4pl(c, bottom, top, ct, slope) for c in cycles]
        
        return {
            'bottom': bottom,
            'top': top,
            'ct': ct,
            'slope': slope,
            'fitted_curve': fitted_curve,
            'r_squared': calculate_r_squared(fluorescence, fitted_curve)
        }
    except:
        # Eğri uydurma başarısız olursa
        return None

def calculate_r_squared(y_true, y_pred):
    """
    R² değerini hesapla (belirlilik katsayısı)
    """
    mean_y = np.mean(y_true)
    ss_total = sum((y - mean_y) ** 2 for y in y_true)
    ss_residual = sum((y_true[i] - y_pred[i]) ** 2 for i in range(len(y_true)))
    
    if ss_total == 0:
        return 0  # Veri sabit, R² tanımsız
    
    return 1 - (ss_residual / ss_total)

def analyze_efficiency_from_curve(cycles, fluorescence):
    """
    PCR verimliliğini eğri eğiminden hesapla
    
    E = 10^(-1/slope) - 1
    
    Parameters:
    -----------
    cycles : list
        Döngü sayıları
    fluorescence : list
        Floresan değerleri
        
    Returns:
    --------
    float: PCR verimliliği (0-1 arası)
    """
    # Log10 dönüşümü
    log_fluorescence = []
    for f in fluorescence:
        if f > 0:
            log_fluorescence.append(np.log10(f))
        else:
            log_fluorescence.append(None)
    
    # Eksponansiyel fazı bul (en yüksek eğimli bölge)
    window_size = 4
    max_slope = 0
    exp_phase_start = 0
    
    for i in range(len(cycles) - window_size):
        x = cycles[i:i+window_size]
        y = [lf for lf in log_fluorescence[i:i+window_size] if lf is not None]
        
        if len(y) < 2:
            continue
            
        # Lineer regresyon ile eğimi hesapla
        x_valid = x[:len(y)]
        slope, _ = np.polyfit(x_valid, y, 1)
        
        if slope > max_slope:
            max_slope = slope
            exp_phase_start = i
    
    if max_slope > 0:
        # PCR verimliliği hesapla
        efficiency = 10 ** (1 / max_slope) - 1
        return min(1.0, max(0.0, efficiency))  # 0-1 arasında sınırla
    else:
        return 0.0  # Geçerli eksponansiyel faz bulunamadı