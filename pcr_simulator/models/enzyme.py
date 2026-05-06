import numpy as np

class TaqPolymerase:
    """Taq polimeraz enzimi modeli"""
    
    def __init__(self, **kwargs):
        # Varsayılan parametreler
        self.optimal_temp = kwargs.get('optimal_temp', 72)  # °C
        self.extension_rate = kwargs.get('extension_rate', 60)  # baz/saniye
        self.half_life_95c = kwargs.get('half_life_95c', 40)  # dakika (95°C'de)
        self.error_rate = kwargs.get('error_rate', 1e-5)  # hata/baz
        self.processivity = kwargs.get('processivity', 50)  # baz
        self.remaining_activity = 1.0  # Başlangıçta %100 aktivite
        
    def calculate_activity(self, temperature):
        """Sıcaklığa bağlı enzim aktivitesini hesapla"""
        # Sıcaklık çok düşükse
        if temperature < 45:
            return 0.2  # Minimal aktivite
            
        # Optimum sıcaklık civari (Gaussian model)
        if 45 <= temperature <= self.optimal_temp + 15:
            return np.exp(-0.5 * ((temperature - self.optimal_temp) / 10)**2)
            
        # Yüksek sıcaklık inaktivasyonu
        if temperature > self.optimal_temp + 15:
            # 95°C'de yarı ömür kullanarak inaktivasyon hesapla
            inactivation_factor = 2**((95 - temperature) / 10)  # Her 10°C için ~2 kat hız değişimi (Q10)
            decay_rate = np.log(2) / (self.half_life_95c * inactivation_factor)
            # 1 dakikalık sıcaklık maruziyeti için aktivite kaybı
            activity_loss = np.exp(-decay_rate)
            return max(0.05, activity_loss)  # Minimum %5 aktivite kalır
            
    def update_thermal_degradation(self, temperature, time):
        """Termal degredasyon sonucu aktivite kaybını güncelle"""
        if temperature > 85:  # Yüksek sıcaklıklarda degredasyon
            # Arrhenius modeli bazlı degredasyon
            inactivation_factor = 2**((95 - temperature) / 10)
            decay_rate = np.log(2) / (self.half_life_95c * inactivation_factor)
            self.remaining_activity *= np.exp(-decay_rate * time)
            
    def calculate_error_probability(self, base_length):
        """Belirli uzunluktaki dizide en az bir hata olma olasılığını hesapla"""
        return 1 - (1 - self.error_rate)**base_length