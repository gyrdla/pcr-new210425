# pcr_simulator/core/simulator.py

import time
import logging
import numpy as np
from ..models.dna import DNA, DNASequence
from ..models.enzyme import Polymerase, TaqPolymerase
from ..models.primer import Primer
from ..models.components import ReactionComponents, ReactionBuffer, MgCl2, DNTP

class PCRSimulator:
    """Ana PCR simülasyon motoru"""
    
    def __init__(self, template_dna=None, forward_primer=None, reverse_primer=None, 
                 polymerase=None, components=None, cycle_count=30):
        """
        PCR Simülatörünü başlatır.
        
        Args:
            template_dna (DNA): Hedef DNA dizisi
            forward_primer (Primer): İleri primer
            reverse_primer (Primer): Geri primer
            polymerase (Polymerase): Kullanılacak polimeraz enzimi
            components (ReactionComponents): Reaksiyon bileşenleri (dNTP, MgCl2, vb.)
            cycle_count (int): Simüle edilecek PCR döngü sayısı
        """
        # Temel bileşenler
        self.template_dna = template_dna
        self.primers = [forward_primer, reverse_primer] if forward_primer and reverse_primer else []
        self.forward_primer = forward_primer
        self.reverse_primer = reverse_primer
        self.polymerase = polymerase or TaqPolymerase()
        self.components = components or ReactionComponents()
        self.cycle_count = cycle_count
        
        # Varsayılan bileşenler
        self.buffer = getattr(components, 'buffer', ReactionBuffer())
        self.mgcl2 = getattr(components, 'mgcl2', MgCl2(concentration=1.5))  # mM
        self.dntp = getattr(components, 'dntp', DNTP(concentration=0.2))     # mM
        
        # Simülasyon sonuçlarını saklamak için
        self.results = {
            'amplicons': [],
            'efficiency': [],
            'cycle_data': [],
            'copy_numbers': [1],    # Başlangıç kopya sayısı
            'fluorescence': [0]     # Başlangıç floresan seviyesi
        }
        
        # Loglama ayarları
        self.logger = logging.getLogger(__name__)
        self.logger.info("PCR Simulator initialized successfully")
    def setup_reaction(self, template, primers=None, **kwargs):
        """Reaksiyon parametrelerini ayarla"""
        # Template DNA'yı ayarla
        self.template_dna = template if isinstance(template, DNA) else DNA(template)
        
        # Primerleri ayarla
        if primers:
            if isinstance(primers, list):
                self.primers = primers
                if len(primers) >= 2:
                    self.forward_primer = primers[0]
                    self.reverse_primer = primers[1]
            else:
                # Tek primer olduğunda
                self.primers = [primers]
                self.forward_primer = primers
        
        # İsteğe bağlı parametreler
        if 'polymerase' in kwargs:
            self.polymerase = kwargs['polymerase']
        if 'buffer' in kwargs:
            self.buffer = kwargs['buffer']
        if 'mgcl2' in kwargs:
            self.mgcl2 = kwargs['mgcl2']
        if 'dntp' in kwargs:
            self.dntp = kwargs['dntp']
        if 'components' in kwargs:
            self.components = kwargs['components']
        if 'cycle_count' in kwargs:
            self.cycle_count = kwargs['cycle_count']
        
        self.logger.info(f"Reaction setup complete with {len(self.primers)} primers")
    def run_simulation(self):
        """
        Tüm PCR simülasyonunu çalıştırır.
        
        Returns:
            dict: Simülasyon sonuçları
        """
        self.logger.info(f"Starting PCR simulation with {self.cycle_count} cycles")
        start_time = time.time()
        
        # İlk aşama: Başlangıç denatürasyonu
        self._initial_denaturation()
        
        # Ana döngüler
        for cycle in range(1, self.cycle_count + 1):
            self.logger.info(f"Running cycle {cycle}")
            cycle_data = self._run_cycle(cycle)
            self.results['cycle_data'].append(cycle_data)
            
            # Kopya sayısı ve floresan hesaplamaları
            efficiency = cycle_data['efficiency']
            self.results['efficiency'].append(efficiency)
            
            # Yeni kopya sayısı hesapla
            new_copies = self.results['copy_numbers'][-1] * (1 + efficiency)
            self.results['copy_numbers'].append(new_copies)
            
            # Floresan sinyalini modelleyelim
            new_fluorescence = self._calculate_fluorescence(new_copies)
            self.results['fluorescence'].append(new_fluorescence)
        
        # Son uzama
        self._final_extension()
        
        # Ct değeri hesapla
        self.results['ct_value'] = self._calculate_ct()
        
        end_time = time.time()
        self.results['total_time'] = end_time - start_time
        self.logger.info(f"PCR simulation completed in {self.results['total_time']:.2f} seconds")
        
        return self.results
        
    def run_pcr(self, cycles=None, temp_profile=None, time_profile=None, fluorescent_dye=True):
        """Tam PCR reaksiyonunu çalıştır - Kısayol metodu"""
        # Eğer döngü sayısı belirtilmişse güncelle
        if cycles:
            self.cycle_count = cycles
            
        # Varsayılan ısı profili
        if temp_profile is None:
            temp_profile = [95, 55, 72]  # Denatürasyon, Annealing, Ekstansiyon
        
        # Varsayılan süre profili (saniye)
        if time_profile is None:
            time_profile = [30, 30, 60]
            
        # Parametreleri sonuçlara ekle
        self.results['temp_profile'] = temp_profile
        self.results['time_profile'] = time_profile
        self.results['fluorescent_dye'] = fluorescent_dye
        
        # Simülasyonu çalıştır
        return self.run_simulation()
    def _initial_denaturation(self, temp=95, time_seconds=300):
        """İlk denatürasyon aşamasını simüle eder"""
        self.logger.debug(f"Initial denaturation: {temp}°C for {time_seconds} seconds")
        # Burada DNA'nın ilk denatürasyonu simüle edilecek
        success_rate = self._calculate_denaturation_success(temp, time_seconds)
        return {'temp': temp, 'time': time_seconds, 'success_rate': success_rate}
    
    def _run_cycle(self, cycle_number):
        """
        Tek bir PCR döngüsünü simüle eder.
        
        Args:
            cycle_number (int): Mevcut döngü numarası
            
        Returns:
            dict: Bu döngüye ait veriler
        """
        # 1. Denatürasyon
        denatured_dna = self._denaturation(temp=95, time_seconds=15)
        
        # 2. Primer bağlanması
        annealing_result = self._annealing(temp=55, time_seconds=30)
        
        # 3. Uzama
        extension_result = self._extension(temp=72, time_seconds=60)
        
        # Bu döngüye ait verimliliği hesapla
        cycle_efficiency = self._calculate_cycle_efficiency(
            denatured_dna['success_rate'],
            annealing_result['bound_primers'],
            extension_result['efficiency']
        )
        
        # Bu döngüye ait verileri topla
        cycle_data = {
            'cycle_number': cycle_number,
            'denaturation': denatured_dna,
            'annealing': annealing_result,
            'extension': extension_result,
            'amplicon_count': len(extension_result.get('new_amplicons', [])),
            'efficiency': cycle_efficiency
        }
        
        return cycle_data
    
    def _denaturation(self, temp, time_seconds):
        """DNA denatürasyonunu simüle eder"""
        # Isı etkisiyle DNA'nın ayrılması simülasyonu
        success_rate = self._calculate_denaturation_success(temp, time_seconds)
        return {'temp': temp, 'time': time_seconds, 'success_rate': success_rate}
    
    def _annealing(self, temp, time_seconds):
        """Primer bağlanma aşamasını simüle eder"""
        # Primerlerin hedef DNA'ya bağlanma simülasyonu
        if not self.primers:
            return {'temp': temp, 'time': time_seconds, 'bound_primers': 0, 'success_rate': 0}
            
        # Primerlerin bağlanma olasılığını hesapla
        bound_forward = self._calculate_primer_binding(self.forward_primer, temp) if self.forward_primer else 0
        bound_reverse = self._calculate_primer_binding(self.reverse_primer, temp) if self.reverse_primer else 0
        
        avg_bound = (bound_forward + bound_reverse) / max(1, len(self.primers))
        
        return {
            'temp': temp, 
            'time': time_seconds, 
            'bound_primers': avg_bound,
            'forward_binding': bound_forward,
            'reverse_binding': bound_reverse
        }
        
    def _extension(self, temp, time_seconds):
        """Uzama aşamasını simüle eder"""
        # Polimeraz enziminin DNA sentezi simülasyonu
        if not self.polymerase:
            return {'temp': temp, 'time': time_seconds, 'new_amplicons': [], 'efficiency': 0}
            
        # Enzim aktivitesini hesapla
        enzyme_activity = self._calculate_enzyme_activity(temp)
        
        # dNTP ve MgCl2 konsantrasyonlarının etkisi
        dntp_factor = self._calculate_dntp_effect()
        mgcl2_factor = self._calculate_mgcl2_effect()
        
        # Sentez verimliliği
        efficiency = enzyme_activity * dntp_factor * mgcl2_factor
        
        # Yeni amplikonları simüle et 
        new_amplicons = []  # Gerçek uygulama için burada amplikonlar oluşturulacak
        
        return {
            'temp': temp, 
            'time': time_seconds, 
            'new_amplicons': new_amplicons,
            'efficiency': efficiency,
            'enzyme_activity': enzyme_activity,
            'dntp_factor': dntp_factor,
            'mgcl2_factor': mgcl2_factor
        }
    
    def _final_extension(self, temp=72, time_seconds=300):
        """Son uzama aşamasını simüle eder"""
        self.logger.debug(f"Final extension: {temp}°C for {time_seconds} seconds")
        # Son uzama simülasyonu
        enzyme_activity = self._calculate_enzyme_activity(temp)
        # Uzun süre faktörü
        time_factor = min(1.0, time_seconds / 300)  # 5 dakika için normalizasyon
        
        final_efficiency = enzyme_activity * time_factor
        
        return {
            'temp': temp,
            'time': time_seconds,
            'efficiency': final_efficiency
        }
    def _calculate_denaturation_success(self, temp, time_seconds):
        """Denatürasyon başarı oranını hesaplar"""
        # Basit bir model: Sıcaklık 90°C'nin üzerindeyse ve zaman yeteri kadarsa başarılı
        if temp < 90:
            base_success = 0.5 + (temp - 90) * 0.1  # Düşük sıcaklıklarda daha az başarı
        else:
            base_success = 0.9 + min(0.1, (temp - 90) * 0.02)  # Yüksek sıcaklıklarda daha fazla başarı
            
        # Zaman faktörü
        time_factor = min(1.0, time_seconds / 15)  # 15 saniye için normalize edilmiş
        
        return min(0.99, base_success * time_factor)  # En fazla %99 başarı
    
    def _calculate_primer_binding(self, primer, temp):
        """Primer bağlanma olasılığını hesaplar"""
        if not primer:
            return 0
            
        # Primer Tm (erime sıcaklığı) değeri hesaplanmalı
        tm = getattr(primer, 'melting_temp', 55)  # Varsayılan 55°C
        
        # Sıcaklığa bağlı bağlanma olasılığı
        if temp > tm + 5:
            binding_probability = 0.1  # Çok sıcak, primer zor bağlanır
        elif temp < tm - 10:
            binding_probability = 0.3  # Çok soğuk, özgül olmayan bağlanma
        else:
            # Optimal aralık
            binding_probability = 1.0 - 0.15 * abs(temp - (tm - 5)) / 5
            
        return binding_probability
    
    def _calculate_enzyme_activity(self, temp):
        """Enzim aktivitesini hesaplar"""
        if not self.polymerase:
            return 0
            
        # Enzimin optimal ve maksimum sıcaklıkları
        optimal_temp = getattr(self.polymerase, 'optimal_temp', 72)
        max_temp = getattr(self.polymerase, 'max_temp', 95)
        
        if temp > max_temp:
            return 0.1  # Enzim çoğunlukla inaktif
        
        # Arrhenius benzeri model
        temp_diff = abs(temp - optimal_temp)
        activity = max(0.1, 1.0 - 0.03 * temp_diff)
        
        return activity
    
    def _calculate_dntp_effect(self):
        """dNTP konsantrasyonunun etkisini hesaplar"""
        if not hasattr(self, 'dntp') or not self.dntp:
            return 0.5
            
        conc = getattr(self.dntp, 'concentration', 0.2)
        
        if conc < 0.1:
            return 0.5  # Çok düşük
        elif conc > 1.0:
            return 0.8  # Çok yüksek
        else:
            # Optimal aralık
            return 0.8 + 0.2 * (0.4 - abs(conc - 0.4)) / 0.3
    
    def _calculate_mgcl2_effect(self):
        """MgCl2 konsantrasyonunun etkisini hesaplar"""
        if not hasattr(self, 'mgcl2') or not self.mgcl2:
            return 0.5
            
        conc = getattr(self.mgcl2, 'concentration', 1.5)
        
        if conc < 1.0:
            return 0.5  # Çok düşük
        elif conc > 3.0:
            return 0.7  # Çok yüksek
        else:
            # Optimal aralık
            return 0.8 + 0.2 * (2.0 - abs(conc - 2.0)) / 1.0
    
    def _calculate_cycle_efficiency(self, denaturation_success, binding_probability, extension_efficiency):
        """Döngü verimliliğini hesaplar"""
        # Basit bir çarpımsal model
        return denaturation_success * binding_probability * extension_efficiency
    
    def _calculate_fluorescence(self, copy_number):
        """Floresan sinyalini hesaplar"""
        # Basit doğrusal model
        base_signal = 0.01 * copy_number
        
        # Satürasyon modeli
        saturated_signal = 100 * (1 - np.exp(-0.00001 * copy_number))
        
        # Gürültü ekle
        noise = np.random.normal(0, 0.05 * saturated_signal)
        
        return max(0, saturated_signal + noise)
    
    def _calculate_ct(self):
        """Ct değerini hesaplar"""
        fluorescence = self.results['fluorescence']
        if not fluorescence or max(fluorescence) < 1:
            return None
            
        # Eşik değerini hesapla (maksimum değerin %10'u)
        threshold = max(fluorescence) * 0.1
        
        # Eşik değerini geçen ilk döngüyü bul
        for i, value in enumerate(fluorescence):
            if value > threshold:
                # Doğrusal interpolasyon ile hassas Ct hesapla
                if i > 0:
                    prev_value = fluorescence[i-1]
                    frac = (threshold - prev_value) / (value - prev_value)
                    return (i-1) + frac
                return i
                
        return None