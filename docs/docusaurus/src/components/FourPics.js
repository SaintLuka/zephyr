import React from 'react';
import {PhotoProvider, PhotoView} from "react-photo-view";
import useBaseUrl from '@docusaurus/useBaseUrl';

export default function FourPics({ n }) {
  const padded = String(n).padStart(2, '0');
  const src_c = useBaseUrl(`img/riemann2D/test_${padded}c.png`);
  const src_d = useBaseUrl(`img/riemann2D/test_${padded}d.png`);
  const src_e = useBaseUrl(`img/riemann2D/test_${padded}e.png`);
  const src_f = useBaseUrl(`img/riemann2D/test_${padded}f.png`);
  return (
    <PhotoProvider
      overlayRender={({ overlay }) => (
          <div style={{
            position: 'absolute',
            bottom: 0,
            left: 0,
            width: '100%',
            background: 'rgba(0, 0, 0, 0.6)',
            color: '#fff',
            textAlign: 'center',
            padding: '15px',
            zIndex: 999999
          }}>
            {overlay}
          </div>
      )}>
      <div style={{ display: 'flex', gap: '10px' }}>
        <b style={{ width: '40px', flexShrink: 0 }}>№{n}</b>
        <PhotoView src={src_c} overlay="Линии уровня, референсная сетка">
          <img src={src_c} alt="1" style={{ width: "23%", cursor: 'zoom-in' }} />
        </PhotoView>
        <PhotoView src={src_d} overlay="Плотность, референсная сетка">
          <img src={src_d} alt="2" style={{ width: "23%", cursor: 'zoom-in' }} />
        </PhotoView>
        <PhotoView src={src_e} overlay="Плотность, адаптивная сетка">
          <img src={src_e} alt="3" style={{ width: "23%", cursor: 'zoom-in' }} />
        </PhotoView>
        <PhotoView src={src_f} overlay="Уровни адаптации">
          <img src={src_f} alt="3" style={{ width: "23%", cursor: 'zoom-in' }} />
        </PhotoView>
      </div>
      <br></br>
    </PhotoProvider>
  );
}
