import numpy as np

class ReactionBuffer:
    """PCR tampon çözeltisi modeli"""
    
    def __init__(self, pH=8.3, ion_strength=50):
        """
        pH: Tampon çözeltinin pH değeri
        ion_strength: İyon yoğunluğu (mM)
        """
        self.pH = pH
        self.ion_strength = ion_strength
        
    def get_denaturation_effect(self, temperature):
        """Tamponun denatürasyon üzerindeki etkisi"""
        # pH denatürasyonu etkiler
        if self.pH < 7.5:
            # Düşük pH DNA denatürasyonunu zorlaştırır
            return 0.8
        elif 7.5 <= self.pH <= 8.5:
            # Optimal pH aralığı
            return 1.0
        else:
            # Yüksek pH DNA'yı daha kolay denatüre eder
            return 1.1
            
    def get_extension_effect(self):
        """Tamponun ekstansiyon üzerindeki etkisi"""
        # Taq polimeraz için optimal pH ~8.3
        ph_effect = np.exp(-0.5 * ((self.pH - 8.3) / 0.5)**2)  # Gaussian model
        
        # İyon yoğunluğu etkisi
        if self.ion_strength < 30:
            ion_effect = 0.7  # Çok düşük iyon gücü
        elif 30 <= self.ion_strength <= 70:
            ion_effect = 1.0  # Optimal aralık
        else:
            ion_effect = 0.9  # Yüksek iyon gücü
            
        return ph_effect * ion_effect
        
    def get_annealing_effect(self):
        """Tamponun annealing üzerindeki etkisi"""
        # Benzer etkileri hesapla
        return self.get_extension_effect()


class MgCl2:
    """Magnezyum klorür modeli"""
    
    def __init__(self, concentration=1.5):
        """
        concentration: MgCl2 konsantrasyonu (mM)
        """
        self.concentration = concentration
        
    def get_annealing_effect(self, temperature):
        """MgCl2'nin primer bağlanması üzerindeki etkisi"""
        # MgCl2 konsantrasyonu primer bağlanmasını etkiler
        if self.concentration < 0.5:
            return 0.4  # Çok düşük MgCl2
        elif 0.5 <= self.concentration < 1.5:
            return 0.7 + 0.2 * self.concentration  # Düşük MgCl2
        elif 1.5 <= self.concentration <= 4.0:
            return 1.0  # Optimal aralık
        else:
            # Yüksek MgCl2 spesifikliği azaltır ama genel bağlanma artar
            return 1.0 - 0.05 * (self.concentration - 4.0)
            
    def get_extension_effect(self):
        """MgCl2'nin DNA uzaması üzerindeki etkisi"""
        # MgCl2 DNA polimeraz için kofaktördür
        if self.concentration < 1.0:
            return 0.5 + 0.3 * self.concentration  # Doğrusal artış
        elif 1.0 <= self.concentration <= 3.0:
            return 0.8 + 0.1 * self.concentration  # Daha yavaş artış
        else:
            return 1.1  # Maksimum etki


class DNTP:
    """dNTP (deoksinükleotid trifosfat) modeli"""
    
    def __init__(self, concentration=0.2):
        """
        concentration: dNTP konsantrasyonu (mM)
        """
        self.concentration = concentration
        self.initial_concentration = concentration
        
    def get_availability_factor(self, cycle_number, amplicon_length, copy_number):
        """Döngü sayısına göre dNTP tüketim faktörünü hesapla"""
        # dNTP tüketimi hesabı (basitleştirilmiş)
        consumed = amplicon_length * copy_number * 2  # Her yeni amplikon için gereken dNTP miktarı
        
        # Molar hesaplama (çok basitleştirilmiş)
        # 1 mM dNTP yaklaşık 6.022 x 10^17 molekül/µL demektir
        available_dntp = self.initial_concentration * 6.022e17  # Başlangıçtaki molekül sayısı
        
        if consumed >= available_dntp:
            return 0.1  # dNTP tükendi, minimal reaksiyon
        else:
            remaining_ratio = (available_dntp - consumed) / available_dntp
            return max(0.1, remaining_ratio)  # En az %10 verimlilik